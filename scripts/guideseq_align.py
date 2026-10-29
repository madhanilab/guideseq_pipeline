import csv, gzip, pickle, math
import os
from collections import defaultdict
from os import walk
import multiprocessing as mp
import guideseq_cutadapt as gs
from umi_tools import UMIClusterer

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

class settings:
    def __init__(self):
        #global variables for settings / defaults
        self.library = os.path.join(REPO, 'data', 'cn_libraryv3.csv')
        self.dir = None
        self.out = None
        self.threads = 2
        self.logpath = None
        self.help = False
        self.combine = True #should we combine UMIs that look similar? (significant increase in runtime)
        self.pickle = False
        self.csv = True
        self.prune = True #should we get rid of UMIs + associated counts that fall below expected diversity threshhold?
        self.distro = False
        self.umidedup = True #you should always use umi-tools. turn this off just for fun

class sgRNA:
    def __init__(self):
        self.sg = [] #list of line numbers
        self.cnag = ''
        self.umi_dict = {}
        self.umi_unique = 0
        self.umi_dist_distro = []

def main():
    gs.parse_args(set)
    if set.help == True:
        print('no help for you here yet, sorry!')
        return
    if set.dir == None:
        raise Exception('Input error, must specify directory!')

    files = gs.get_fastq_and_sanitize(set.dir)
    if set.combine == False:
        for file_root in files:
            sg_lib = init_library_dict()
            align(file_root, sg_lib)
            write_sglib(sg_lib, file_root[0])
    elif set.combine == True:
        filedict = defaultdict(list)
        for file_root in files:
            filedict[file_root[0]].append((file_root[0], file_root[1]))
        for key in filedict.keys():
            sg_lib = init_library_dict()
            for file_root in filedict[key]:
                align(file_root, sg_lib)
            queue = []
            for sg in sg_lib.keys():
                if sg == 'unmapped':
                    continue
                else:
                    #invoke_umitools, prune_umis return temp dictionary, method copy to original umi_dict for correct assignment
                    if set.umidedup:
                        if len(sg_lib[sg].umi_dict.keys()) > 1:
                            sg_lib[sg].umi_dict = invoke_umitools(sg_lib[sg].umi_dict).copy()
                    if set.prune:
                        #calculate a threshhold for fraction of the total reads to remove putative contamination (log2(count)+ pseudo) - 2)
                        threshold = max(int(math.log2(len(sg_lib[sg].sg) + 1) - 2), 2)
                        sg_lib[sg].umi_dict = prune_umis(sg_lib[sg].umi_dict, threshold).copy()
                    queue.append((sg, list(sg_lib[sg].umi_dict.keys())))
            #this code looks at the distribution of counts per umi per gene, not relevant in most cases
            if set.distro:
                p = mp.Pool()
                results = p.map(poolhandler, queue)
                p.close()
                p.join()
                for sg, distro in results:
                    sg_lib[sg].umi_dist_distro = distro
            write_sglib(sg_lib, key)

#note, umitools will sort your umi_dict values on readcount values, even if no deduplication occurs (descending order)
def invoke_umitools(umi_dict):
    umi_out = {}
    clusterer = UMIClusterer(cluster_method='directional')
    clustered_umis = clusterer(umi_dict, threshold=1)
    for umi_list in clustered_umis:
        root = umi_list[0] #umitools returns list of lists, first element in each sublist is assumed "correct"
        umi_out[root] = umi_dict[root]
        for umi in umi_list[1:]:
            umi_out[root] += umi_dict[umi]
    return umi_out

def prune_umis(umi_dict, threshold = 1):
    umi_out = {}
    for umi in umi_dict.keys():
        if umi_dict[umi] > threshold:
            umi_out[umi] = umi_dict[umi]
    return umi_out

def collapse(umi_dict : dict):
    temp_umi_dict = {}
    final_umi_dict = {}
    for umi in umi_dict.keys():
        for umi_b in umi_dict.keys():
            if hamming(umi, umi_b) == 1:
                temp_umi_dict[umi] = umi_dict[umi]
                temp_umi_dict[umi_b] = umi_dict[umi_b]
            umi_dict.pop(umi)
            umi_dict.pop(umi_b)
            break
        
        #temp_umi_dict = sg_lib[sg].umi_dict.copy()
        umi_list = []
        #find all umis that are >1 hamming distance away and remove them from consideration

def poolhandler(tup_input):
    sg = tup_input[0]
    umis = tup_input[1]
    distro = find_min_hamming_dist_distro(umis)
    return (sg, distro)

#for n umis, find the minimum hamming distance for each umi to any other umi, return dstribution of minimum distances
def find_min_hamming_dist_distro(list_umi):
    distro = []
    for i in range(10):
        distro.append(0)
    if len(list_umi) < 2:
        return distro    
    for umi_a in list_umi:
        min_dist = 10
        for umi_b in list_umi:
            if umi_a != umi_b:
                dist = hamming(umi_a, umi_b)
                if dist == 1: #little time saving maneuver, since it is meaningless to continue
                    min_dist = 1
                    break
                elif dist < min_dist:
                    min_dist = dist
        distro[min_dist-1] += 1
    return distro

def hamming(s1 : str, s2 : str):
    if len(s1) != len(s2):
        print(s1, s2)
        raise ValueError("Undefined for sequences of unequal length")
    return sum(ch1 != ch2 for ch1, ch2 in zip(s1, s2))

def write_sglib(sg_lib, fname):
    if set.csv:
        with open(set.out + fname + '.csv', 'w', newline='') as csvfile:
            spamwriter = csv.writer(csvfile, delimiter=',')
            spamwriter.writerow(['CNAG', 'sgrna', 'pre_umiprune_counts','post_umiprune_counts','num_umi','distro_umi_optional'])
            for i in sg_lib.keys():
                spamwriter.writerow([sg_lib[i].cnag, i, len(sg_lib[i].sg), sum(sg_lib[i].umi_dict.values()), len(sg_lib[i].umi_dict.keys()), sg_lib[i].umi_dist_distro])
    if set.pickle:
        with open(set.out + fname + '.pickle', 'wb') as f:
            pickle.dump(sg_lib, f)

def align(file_root, sg_lib : dict):
    r1 = str(set.dir + file_root[0] + '_R1_' + file_root[1])
    r2 = str(set.dir + file_root[0] + '_R2_' + file_root[1])

    r1_lines = parse_fastq(r1)
    r2_lines = parse_fastq(r2)

    for i in range(len(r1_lines)):
        check_str = r1_lines[i][0:20]
        if check_str in sg_lib.keys():
            sg_lib[check_str].sg.append(i)
            umi = r2_lines[i][0:10].encode('ASCII') #store as bytestring for umi_tools
            if umi not in sg_lib[check_str].umi_dict.keys():
                sg_lib[check_str].umi_dict[umi] = 1
            else:
                sg_lib[check_str].umi_dict[umi] += 1
        else:
            sg_lib['unmapped'].sg.append(i)
            sg_lib['unmapped'].umi_dict[r2_lines[i][0:10].encode('ASCII')] = 1        
    return sg_lib

#https://stackoverflow.com/questions/6832554/multiprocessing-how-do-i-share-a-dict-among-multiple-processes
def init_library_dict():
    sg_lib = {}
    try:
        with open(set.library) as f:
            read_in = [line.rstrip() for line in f]
    except:
        raise Exception('guide library file could not be found')
    for i in read_in:
        cnag, sg = i.split(',')
        sg_lib[sg] = sgRNA()
        sg_lib[sg].cnag = cnag 
        sg_lib['unmapped'] = sgRNA()
        sg_lib['unmapped'].cnag = 'none'
    return sg_lib

def parse_fastq(in_file):
    if in_file.split('.')[-1] == 'gz':
        f = gzip.open(in_file, mode='rt')
    else:
        f = open(in_file)
    read_in = [line.rstrip() for line in f][1::4]
    f.close()
    return read_in


if __name__ == '__main__':
    set = settings()
    main()
