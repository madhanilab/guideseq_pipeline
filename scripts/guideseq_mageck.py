import getopt, sys, pickle, csv, subprocess, glob, os
import numpy as np
from collections import defaultdict

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

class settings:
    def __init__(self):
        #global variables for settings / defaults
        self.libpath = os.path.join(REPO, 'data', 'cn_libraryv3.csv')
        self.samples = None
        self.dir = None
        self.out = None
        self.logpath = None
        self.help = False
        self.conditions = ['ypd']
        self.init_label = 'NT0'
        self.synthetic = False

class sgRNA:
    def __init__(self):
        self.sg = [] #list of line numbers
        self.cnag = ''
        self.umi_dict = {}
        self.umi_unique = 0
        self.umi_dist_distro = []

def main():
    parse_args(set)
    if set.help == True:
        print('no help for you here yet, sorry!')
        return
    if set.dir == None:
        raise Exception("Input error, please specify input directory using -d or --dir")
    if os.path.isfile(set.samples) == False:
        raise Exception("Input error, must specify .csv with samples listed -s or --samples")
        #terminates program here with error if no input specified
    sclist = parse_name_combos()
    #print(sclist)
    run_mageck(sclist)

#parse called arguments, assigns them to global settings object
def parse_args(set):
    try:
        options, extra_arg = getopt.getopt(sys.argv[1:], "hs:d:o:l:", 
                                                ["help",
                                                "samples=",
                                                "dir=",
                                                "out=",
                                                "lib=",
                                                "conditions=",
                                                "init=",
                                                "synthetic"])
    except:
        raise Exception("Input error, please check your arguments")

    def checkslash(val):
        if val[-1] == '/':
            return val
        else:
            return val + '/'

    for name, value in options:
        match name:
            case ('-h' | '--help'):
                set.help = True
            case ('-s' | '--samples'):
                set.samples = value
            case ('-d' | '--dir'):
                set.dir = checkslash(value)
            case ('-o' | '--out'):
                set.out = checkslash(value)
            case ('--init'):
                set.init_label = value
            case ('--conditions'):
                set.conditions = list(value.split(','))
                print('The conditions you specified were parsed as follows:')
                print(set.conditions)
            case ('--lib'):
                if value.split('.')[-1] == 'csv':
                    set.libpath = value
                else:
                    raise Exception("library argument must point to a .csv file containing guide library (target gene, sequence)")
            #option to swap to synthetic lethal mode
            case ('--synthetic'):
                set.synthetic = True
    if set.out == None:
        set.out = set.dir
    else:
        if not os.path.exists(set.out):
            os.makedirs(set.out)

def parse_name_combos():
    with open(set.samples) as f:
        lines = [line.rstrip() for line in f]
    sample_combos = [list(line.split(',')) for line in lines]
    for sample_combo in sample_combos[1:]:
        if len(sample_combo) != len(sample_combos[0]):
            raise Exception('Error: script expects that all samples will have the same # of replicates')
    sample_combo_list = []

    if set.synthetic:
        for sample_combo in sample_combos[1:]:
            wt = ['_'.join([sample, set.init_label]) for sample in sample_combos[0]]
            mut = ['_'.join([sample, set.init_label]) for sample in sample_combo]
            nca = wt + mut
            sample_combo_list.append(nca)
    else:
        for sample_combo in sample_combos:
            for condition in set.conditions:
                t0 = ['_'.join([sample, set.init_label]) for sample in sample_combo]
                t1 = ['_'.join([sample, condition]) for sample in sample_combo]
                nca = t0 + t1
                sample_combo_list.append(nca)
    return sample_combo_list

def call_arg(arg_ : list):
    p = subprocess.Popen(arg_, stdout = subprocess.PIPE, stderr = subprocess.PIPE)
    p.wait()
    #name_root = arg_[-1].split('/')[-1]
    #if set.logpath != None:
    with open(arg_[7]+'.log', 'w') as log:
        for line in p.stdout:
            log.write(line.decode())
        for line in p.stderr:
            log.write(line.decode())

def run_mageck(sclists):
    #read and keep in variable all .pickle files in a directory
    input_path = f'{set.dir}*.pickle'
    filepaths = glob.glob(input_path)
    filepath_dict = {}
    for filepath in filepaths:
        _ = filepath.split('/')[-1]
        __ = _.split('.')[0]
        reference_name = '_'.join(__.split('_'))
        filepath_dict[reference_name] = filepath
    if len(filepath_dict) == 0:
        raise Exception("Script could not find any .pickle files. Check your input path again?")
    #print(filepath_dict.keys())
    args = []
    for sclist in sclists:
        def open_pickle(sc):
            with open(filepath_dict[sc], 'rb') as f:
                sglib = pickle.load(f)                
            #run math to calculate threshholds based on t0     
            if sc.split('_')[-1] == set.init_label:
                umi_stats = defaultdict(list)
                for sgrna in sglib:
                    if sgrna == 'unmapped':
                        continue
                    else:
                        #print(len(sglib[sgrna].sg), sum(sglib[sgrna].umi_dict.values()), len(sglib[sgrna].umi_dict))
                        counts = np.log10(sum(sglib[sgrna].umi_dict.values())+1)
                        num_umi = len(sglib[sgrna].umi_dict)
                        umi_stats[num_umi].append(counts)
                threshholddict = {}
                #get IQR and set threshhold to Q3 + .75 * IQR
                for num_umi in umi_stats:
                    data = umi_stats[num_umi]
                    Q1 = np.percentile(data, 25)
                    Q3 = np.percentile(data, 75)
                    IQR = Q3 - Q1
                    #threshhold = np.mean(data) + 3*np.std(data)
                    threshhold = Q3 + (.5 + .25*num_umi)*IQR
                    threshholddict[num_umi] = 10**(threshhold)
                #if any sgrna has counts > threshhold allowed per # umi, rewrite to 0. will later exclude
                for sgrna in sglib:
                    if sgrna == 'unmapped':
                        continue
                    count = sum(sglib[sgrna].umi_dict.values())
                    num_umi = len(sglib[sgrna].umi_dict)
                    if count >= threshholddict[num_umi]:
                        sglib[sgrna].umi_dict = dict.fromkeys(sglib[sgrna].umi_dict, 0)
            return sglib
        sg_lib_array = []
        for sc in sclist:
            sg_lib_array.append(open_pickle(sc))
        nameroot = sclist[-1]

        #write counts file for mageck
        with open(f'{set.out}{nameroot}.txt', 'w') as csvfile:
            fields = ['sgRNA', 'gene'] + sclist
            writer = csv.writer(csvfile, delimiter ='\t')
            writer.writerow(fields)
            rows = []
            #cnag counter counts how many time a cnag shows up, i.e. how many guides per cnag
            cnag_counter = {}

            #make first pass filter for bad guides
            for key in sg_lib_array[0].keys():
                if key == 'unmapped':
                    continue
                if not set.synthetic:
                    #eliminate any guides below counts threshhold. arbitrarily set to 10 by default
                    #add an option to adjust this later for the user
                    counts_floor = 10
                    #if any of the t0 samples < counts floor, skip. t0 samples should be the first half of the samples in sg_lib_array
                    mid = len(sg_lib_array)//2
                    if any(sum(sg_lib[key].umi_dict.values()) < counts_floor for sg_lib in sg_lib_array[:mid]):
                        continue

                cnag_ = sg_lib_array[0][key].cnag
                row = [key, cnag_] + [sum(sg_lib[key].umi_dict.values()) for sg_lib in sg_lib_array]
                cnag_counter[cnag_] = (cnag_counter.get(cnag_) or 0) + 1
                rows.append(row)
            
            #second pass filter to remove any cnags with low guide #'s
            for row in rows:
                cnag__ = row[1]
                #if a cnag has < threshhold guides, skip it
                guide_threshhold = 1
                if cnag_counter[cnag__] <= guide_threshhold:
                    continue
                #write counts
                writer.writerow(row)
        #generate design.txt file for mageck, specifying comparisons to be made
        with open(f'{set.out}{nameroot}_design.txt', 'w') as csvfile:
            fields = [['Samples', 'baseline', nameroot]] \
                    + [[nc, 1, 0] for nc in sclist[:len(sclist)//2]] \
                    + [[nc, 1, 1] for nc in sclist[len(sclist)//2:]]
            writer = csv.writer(csvfile, delimiter = '\t')
            writer.writerows(fields)
        mageckdir = set.out + nameroot
        arg = ["mageck", "mle", "-k", set.out + nameroot + '.txt', "-d", set.out + nameroot + '_design.txt', "-n", nameroot,
               "--norm-method", "total", "--no-permutation-by-group", "--threads", "4"]
        args.append((mageckdir, arg))

    #for arg in args:
    #    print(arg)
    for mageckdir, arg in args:
        if not os.path.exists(mageckdir):
            os.makedirs(mageckdir)
        os.chdir(mageckdir)
        call_arg(arg)


if __name__ == '__main__':  
    set = settings()
    main()