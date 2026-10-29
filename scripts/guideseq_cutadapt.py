import subprocess, getopt, sys, glob, re, shutil
from os import path, makedirs
from multiprocessing.dummy import Pool as ThreadPool

class settings:
    def __init__(self):
        #global variables for settings / defaults
        self.dir = None
        self.out = None
        self.threads = 1
        self.logpath = None
        self.help = False

def main():
    parse_args(set)
    if set.help == True:
        print('no help for you here yet, sorry!')
        return
    if set.dir == None:
        raise Exception("Input error, please specify directory using -d or --dir")
        #terminates program here with error if no input specified

    files = get_fastq_and_sanitize(set.dir)
    cutadapt(files)

#parse called arguments, assigns them to global settings object
def parse_args(set):
    try:
        options, extra_arg = getopt.getopt(sys.argv[1:], "hd:o:t:l:p", 
                                                ["help",
                                                "dir=",
                                                "out=",
                                                "logpath=",
                                                "lib=",
                                                "no-combine",
                                                "no-csv",
                                                "pickle",
                                                "no-prune-low-counts",
                                                "calculate-distance"])
    except:
        raise Exception("Input error, please check your arguments")
    #initialize settings

    def checkslash(val):
        if val[-1] == '/':
            return val
        else:
            return val + '/'

    for name, value in options:
        match name:
            case ('-h' | '--help'):
                set.help = True
            case ('-d' | '--dir'):
                set.dir = checkslash(value)
            case ('-o' | '--out'):
                set.out = checkslash(value)
            case ('-l' | '--logpath'):
                set.logpath = checkslash(value)
                if not path.exists(set.logpath):
                    makedirs(set.logpath)
            case ('-t'):
                try:
                    set.threads = int(value)
                except:
                    raise Exception("Input error, number of threads must be integer value")
            #these settings only apply to guideseq_align.py
            case ('--lib'):
                if value.split('.')[-1] == 'csv':
                    set.library = value
                else:
                    raise Exception("library argument must point to a .csv file containing guide library (target gene, sequence)")
            case ('--no-combine'):
                set.combine = False
            case ('--no-csv'):
                set.csv = False
            case ('-p' | '--pickle'):
                set.pickle = True
            case ('--no-prune-low-counts'):
                set.prune = False
            case ('--calculate-distance'):
                set.distro = True
    if set.out == None:
        set.out = set.dir
    else:
        if not path.exists(set.out):
            makedirs(set.out)

#reads directory and strips I1/I2/R1/R2, returning list of filename roots
def get_fastq_and_sanitize(path_):
    '''note: this script considers all instances of a R1 file, i.e. if your target directory contains
    S1_R1.fastq, S1_R1_trim.fastq, they will be considered unique filename roots. This behavior is intended 
    to catch when multiple fastq files with potentially different naming conventions are placed into the same folder'''
    filenames = glob.glob(f'{path_}*_R1_*')  # [] if no files
    temp_dict = {}
    for filename in filenames:
        fastq_name, suffix = filename.split('/')[-1].split('_R1_')
        pattern = re.compile("^[SL][0-9]{1,3}$")
        while pattern.match(fastq_name.split('_')[-1]):
            fastq_name = '_'.join(fastq_name.split('_')[:-1])
        #making some assumptions here: that the filenames will always go S###_L###_R1 etc.
        #getting rid of sample + lane #s to get to real core of the filename
        temp_dict[fastq_name] = suffix #value doesn't matter, just getting uniques, could have used set()
    outlist = []
    for name, suffix in temp_dict.items():
        associated_R1_names = sorted(glob.glob(f'{path_}{name}_*R1_*fastq*'))
        associated_R2_names = sorted(glob.glob(f'{path_}{name}_*R2_*fastq*'))
        if len(associated_R1_names) > 1: #we have multiple samples sharing the same sample identifiers, etc.
            with open(f'{path_}{name}_R1_{suffix}', 'wb') as outfile:
                for infile in associated_R1_names:
                    shutil.copyfileobj(open(infile, 'rb'), outfile, 128*1024)
            with open(f'{path_}{name}_R2_{suffix}', 'wb') as outfile:
                for infile in associated_R2_names:
                    shutil.copyfileobj(open(infile, 'rb'), outfile, 128*1024)
            outlist.append([name, suffix])
        elif len(associated_R1_names) == 1:
            output = associated_R1_names[0].split('/')[-1].split('_R1_')
            if len(output) == 2:
                outlist.append(output)
            else:
                raise Exception('Error: there was an issue with some of your fastq naming convention')
    return outlist

#helper function to make cutadapt call, will output stdout and stderr to log only if logpath has been set
def call_arg(arg_ : list):
    p = subprocess.Popen(arg_, stdout = subprocess.PIPE, stderr = subprocess.PIPE)
    p.wait()
    name_root = arg_[-1].split('/')[-1]
    if set.logpath != None:
        with open(set.logpath + name_root + '.log', 'w') as log:
            for line in p.stdout:
                log.write(line.decode())
            for line in p.stderr:
                log.write(line.decode())

#call cutadapt with settings optimized for guideseq reads
def cutadapt(name_root_list : list):
    args = []
    #compile cmdline args to be called later
    for nameroot in name_root_list:
        #for cutadapt logic settings, see header of program
        trimmed_name = nameroot[0]
        pattern = re.compile("^[SL][0-9]{1,3}$")
        while pattern.match(trimmed_name.split('_')[-1]):
            trimmed_name = '_'.join(trimmed_name.split('_')[:-1])
        arg = ["cutadapt", "-q", "25", "-e", '0.2', 
                "-m", "20:10", "-M", "31:", "--max-n", "0", '-g', 'acaccggcagggtatactgttg',
                "-o", str(set.out + trimmed_name + '_R1_' + 'trim.fastq'),
                "-p", str(set.out + trimmed_name + '_R2_' + 'trim.fastq'),
                str(set.dir + nameroot[0] + '_R1_' + nameroot[1]),
                str(set.dir + nameroot[0] + '_R2_' + nameroot[1])]
        args.append(arg)
    #multiprocessing block
    #sif can't handle more than 1 thread :C
    pool = ThreadPool(set.threads)     #can designate # of threads here if desired, defaults to #cores otherwise
    pool.map(call_arg, args) #call cutadapt to trim reads with poor quality
    pool.close()
    pool.join()

if __name__ == '__main__':
    set = settings()
    main()
