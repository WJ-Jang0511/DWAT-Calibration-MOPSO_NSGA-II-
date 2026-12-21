'''
P.S: Old population (old_pop_ptr) is a parent population, new population (new_pop_ptr)
is a child population and mate population (mate_pop_ptr) is an intermediate population between
transactions. General process starts with an old population which goes through selection to
create mate population which is then used to form a new population through crossover. This
new population goes through mutation to get final new population. Then, new and old populations
go through elitism, crowding distances, nondominated sorting to create a mate population.
This mate population then copied as an old population for the next generation. The same porcess
repeats for every generation.
'''

import copy, sys, numpy, os, random, shutil
import nsga2utilities, DWATutilities
import multiprocessing as mp
from dwat_objectives import collect_evaluations

class nsga2:
    def __init__(self, DWATtxtinoutFolderDirectory, ChangedDWATdir, TargetShed):
        """nsga2 calibration functions"""
        """DWATtxtinout folder should have 'nsga.in' subfolder with nsga2 input files"""

        #Read ('nsga2.def') NSGA-II binary options input
        nsga2def = DWATtxtinoutFolderDirectory+"/nsga2.def"
        nsga2pardef = DWATtxtinoutFolderDirectory+"/nsga2_par.def"
        observed_rch = DWATtxtinoutFolderDirectory+"/OBS_" + str(TargetShed) + ".TXT"
        f = open(nsga2def, "r")
        lines = f.readlines()
        popsize = int(lines[1].split()[1])      #Population size (an even no.)
        ngener = int(lines[2].split()[1])       #the no.of generations
        pcross = float(lines[3].split()[1])     #the cross-over probability (between 0.5 and 1)
        optype = int(lines[4].split()[1])       #Crossover type 1 for Simple one & 2 for Uniform X-over
        bits = int(lines[5].split()[1])         #No.of bits assigned to each variable(parameters)
        pmutprp = float(lines[6].split()[1])    #Mutation prblty proportion range(between 0-1)
        seed = float(lines[7].split()[1])       #random seed(between 0 and 1)
        M = int(lines[8].split()[1])            #Number of grid intervals
        Selected_Func = lines[9].split()[1].split("|")
        FuncOpt = len(Selected_Func)
        f.close()

        #Read 'nsga2_par.def'
        f = open(nsga2pardef, "r")
        lines = f.readlines(); nchrom=0;
        for i in range(1,len(lines)):
            if lines[i][0]=="\n" or lines[i][0]=="-":break;
            nchrom = i #no. of binary-coded variables (--number of parameters--)
        if nchrom <= 0: sys.exit("ERROR: 'nsga2_par.def' files does not have prameters (or paramters doesn't start with 'a','r' or 'v')")
        chrom = 0#Chromosome length (Total Sum of the bit value)
        vlen=[];lim_b=[]; parname = []
        for i in range(nchrom):
            vlen.append(bits) #the no.of bits assigned to the %d variable\n"%(i+1)
            chrom += bits;
            parname.append(lines[i+1].split()[0])
            lim_b.append([float(lines[i+1].split()[1]),float(lines[i+1].split()[2])]) #lower & the upper limits of the %d variable\n"%(i+1)
        pmut_b = pmutprp * 1.0/chrom #the mutation probability for binary strings (between 0 and 1.0/chrom)
        f.close()

        #Read 'observed_rch.txt'
        try:
            f = open(observed_rch, "r")
            lines = f.readlines()
            # Read Observed Streamflow ###########################################################################################3
            header_Obsdata = {};
            # header_Obsdata["NODE"] = lines[0].split(":")[-1]
            # NodeName = lines[0].split(",")[1].replace("\n", "")
            Obsdata = []
            OBS_Date = []
            Nodata_Date =[]
            for i in range(1, len(lines)):
                try:
                    Obsdata.append(float(lines[i].split()[1]))
                    OBS_Date.append(lines[i].split()[0])
                except:
                    Nodata_Date.append(lines[i].split()[0])
            print(f"Excluded {len(Nodata_Date)} observation rows without numeric values.")
            header_Obsdata[TargetShed] = Obsdata
            begindate = OBS_Date[0]
            enddate = OBS_Date[-1]
        except: sys.exit("ERROR: Check the 'OBS_" + str(TargetShed) + ".TXT' file")
        nfunc = FuncOpt #no. of objective functions

        f.close()

        # self.ColumnNo = ColumnNo
        self.begindate = begindate
        self.enddate = enddate
        self.parname=parname
        self.popsize=popsize
        self.ngener=ngener
        self.pcross=pcross
        self.optype=optype
        self.seed=seed
        self.M=M
        self.Selected_Func = Selected_Func
        self.FuncOpt=FuncOpt
        self.OBS_Date=OBS_Date
        self.TargetShed = TargetShed
        # self.FuncOptAvr=FuncOptAvr
        # self.ReadMFrmOut=ReadMFrmOut
        # self.SubbasinPar = SubbasinPar
        self.nchrom=nchrom
        self.vlen=vlen
        self.chrom=chrom
        self.lim_b=lim_b
        self.pmut_b=pmut_b
        self.header_Obsdata=header_Obsdata
        self.nfunc=nfunc
        self.DWATdir=DWATtxtinoutFolderDirectory
        self.ChangedDWATdir = ChangedDWATdir
        #---
        self.nmut=0
        self.ncross=0
        self.old_pop_ptr=nsga2utilities.CreateDefaultPopulation(self.popsize,self.chrom,self.nchrom,self.nfunc)
        self.new_pop_ptr=nsga2utilities.CreateDefaultPopulation(self.popsize,self.chrom,self.nchrom,self.nfunc)
        self.mate_pop_ptr=nsga2utilities.CreateDefaultPopulation(self.popsize,self.chrom,self.nchrom,self.nfunc)
        #/*Initialize the random no generator*/
        self.warmup_random = random_(seed); #
    #-------------------------------------------------------------------------------


    #-------------------------------------------------------------------------------
    def CreateInitialPopulation(self):
        ChangedDWATdir = self.ChangedDWATdir
        old_pop_ptr=self.old_pop_ptr
        #Check if NSGA2.OUT exist
        if not os.path.exists(self.DWATdir+"/NSGA2.OUT"): os.makedirs(self.DWATdir+"/NSGA2.OUT")

        # Allocate the initial population.
        initial_population = nsga2utilities.CreateDefaultPopulation(self.popsize, self.chrom,self.nchrom,self.nfunc)
        # Build equally spaced parameter grids.
        grids = []
        for j in range(len(self.lim_b)):
            LowBound = self.lim_b[j][0]
            UpBound = self.lim_b[j][1]
            parVals = []
            for i in range(self.M+1):
                point = i * 1. / self.M
                parValue = (point * (UpBound - LowBound)) + LowBound
                parVals.append(parValue)
            grids.append(parVals)
        # Sample each grid with replacement.
        for i in range(self.popsize):
            for j in range(self.nchrom):
                rndinteger = int(round(self.M*random.random(),0))
                initial_population["ind"][i]["xbin"][j] = grids[j][rndinteger]
        #################
        #multi-process module start
        initial_population["maxrank"] = 0
        mid_point = [int((self.popsize / len(self.ChangedDWATdir)) * k) for k in range(len(self.ChangedDWATdir))]

        procs = []
        multi_list = []
        for k in range(len(mid_point)):
            multi_list.append([])
            if k == len(mid_point) - 1:
                multi_list[k] = initial_population["ind"][mid_point[k]:]
            else:
                multi_list[k] = initial_population["ind"][mid_point[k]:mid_point[k+1]]

            proc = mp.Process(target=DWATutilities.CalculateObjectiveFunctions, name=str(k+1),
                              args=(multi_list[k], self.header_Obsdata, self.Selected_Func, self.parname, "LHS" + str(k+1), ChangedDWATdir[k], self.OBS_Date, self.TargetShed))
            print("core{0} start: calculating {1} population..".format(str(k+1), len(multi_list[k])))
            proc.start()
            procs.append(proc)

        coreCnt = 1
        collect_evaluations(procs, self.ChangedDWATdir, initial_population["ind"], 0,
                            self.DWATdir, "xbin", self.parname, self.Selected_Func)

        DWATutilities.rankcon(initial_population)
        #multi-process module end <----------------

        #k = 0
        ##/*Function Calculaiton*/
        #Select the first population from initial_population
        n=0
        for rank in range(1,self.popsize+1):
            for i in range(self.popsize):
                if rank >= initial_population["ind"][i]["rank"] and initial_population["ind"][i]["flag"] != 99:
                    old_pop_ptr["ind"][n] = copy.deepcopy(initial_population["ind"][i])
                    n+=1
                    initial_population["ind"][i]["flag"] = 99
                    if n == self.popsize:
                        break
            else:continue
            break
        nsga2utilities.reverse_decode(old_pop_ptr,self.vlen,self.lim_b)
        DWATutilities.rankcon(old_pop_ptr)
        self.old_pop_ptr=old_pop_ptr
    #-------------------------------------------------------------------------------


    #-------------------------------------------------------------------------------
    def CreateChildPopulation(self):
        #Selection
        nsga2utilities.Selection(self.old_pop_ptr,self.mate_pop_ptr,self.warmup_random)
        #Crossover
        if(self.optype == 1): #/*Binary Cross-over*/
            self.ncross = nsga2utilities.crossover(self.new_pop_ptr,self.mate_pop_ptr,self.warmup_random,self.pcross,self.ncross);

        if(self.optype == 2):#/*Binary Uniform Cross-over*/
            self.ncross = nsga2utilities.unicross(self.new_pop_ptr ,self.mate_pop_ptr,self.warmup_random,self.pcross,self.ncross);
        #Mutation
        self.nmut = nsga2utilities.Mutation(self.new_pop_ptr,self.warmup_random,self.pmut_b,self.nmut)
    #-------------------------------------------------------------------------------

    #-------------------------------------------------------------------------------
    def CreateParentPopulation(self, generationNo):
        nsga2utilities.CreateMatePopFromNewandOldPops(self.old_pop_ptr ,self.new_pop_ptr ,self.mate_pop_ptr,generationNo,self.DWATdir)
        nsga2utilities.decode(self.mate_pop_ptr, self.vlen, self.lim_b);
        nsga2utilities.report(self.old_pop_ptr,self.mate_pop_ptr,generationNo,self.ngener,self.DWATdir,self.ncross,self.nmut,self.parname, self.Selected_Func); #Print Report: old_pop_ptr is old population and mate_pop_ptr is here the created old population for next generation
        self.new_pop_ptr = copy.deepcopy(self.mate_pop_ptr);
        self.old_pop_ptr = copy.deepcopy(self.new_pop_ptr); #Parent Population
    #-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------
def advance_random(oldrand):
    #/* Create next batch of 55 random numbers */
    for j1 in range(24):
        new_random = oldrand[j1] - oldrand[j1+31];
        if(new_random < 0.0): new_random = new_random + 1.0;
        oldrand[j1] = new_random;
    for j1 in range(24,55):
        new_random = oldrand [j1] - oldrand [j1-24];
        if(new_random < 0.0): new_random = new_random + 1.0;
        oldrand[j1] = new_random;
    return oldrand

class random_:
    #/* Get random off and running */
    def __init__(self,random_seed): #Warmup_random(random_seed):
        oldrand = numpy.zeros(55,float)
        oldrand[54]=random_seed
        new_random = 0.000000001;
        prev_random = random_seed;
        for j1 in range(1,55):
            ii = (21*j1)%54;
            oldrand[ii] = new_random;
            new_random = prev_random-new_random;
            if(new_random<0.0): new_random = new_random + 1.0;
            prev_random = oldrand[ii];
        self.oldrand = advance_random(advance_random(advance_random(oldrand)));
        self.jrand = 0

    def randomperc(self):
    #/* Fetch a single random number between 0.0 and 1.0 - Subtractive Method */
    #/* See Knuth, D. (1969), v. 2 for details */
    #/* name changed from random() to avoid library conflicts on some machines*/
        self.jrand +=1
        if(self.jrand >= 55):
            self.jrand = 1;
            self.oldrand = advance_random(self.oldrand);
        return self.oldrand[self.jrand]
#-------------------------------------------------------------------------------


