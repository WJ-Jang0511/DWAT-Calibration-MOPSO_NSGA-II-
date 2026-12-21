import os#, sys
import nsga2
import datetime
import nsga2utilities
import DWATutilities
import multiprocessing as mp
from dwat_objectives import collect_evaluations

def NSGAIIalgorithm(DWATtxtinoutDirectory, CoreCnt, TargetShed):

    ChangedDWATdir = nsga2utilities.making_backup(DWATtxtinoutDirectory, CoreCnt)

    NSGAII = nsga2.nsga2(DWATtxtinoutDirectory, ChangedDWATdir, TargetShed)
    Logdirectory = os.path.dirname(DWATtxtinoutDirectory)

    nsga2utilities.tic()

    NSGAII.CreateInitialPopulation()

    #Loop through generations
    TotalNumGenerations = NSGAII.ngener
    i=0
    while i < TotalNumGenerations:
        print(f"Starting NSGA-II update {i + 1} of {TotalNumGenerations}")
        NSGAII.CreateChildPopulation()
        #Thorough selection, crossover and mutation child population created from old population

        nsga2utilities.decode(NSGAII.new_pop_ptr, NSGAII.vlen, NSGAII.lim_b);
        #Turn binary calibration parameters into normal numbers.
        #new_pop_ptr=child population. vlen=the no.of bits assigned to the each calibration parameters. lim_b=range of calibration parameters.

        ##--------------multi-core-----------------
        NSGAII.new_pop_ptr["maxrank"] = 0
        mid_point = [int((NSGAII.popsize / len(NSGAII.ChangedDWATdir)) * k) for k in range(len(NSGAII.ChangedDWATdir))]

        procs = []
        multi_list = []
        for k in range(len(mid_point)):
            multi_list.append([])
            if k == len(mid_point) - 1:
                multi_list[k] = NSGAII.new_pop_ptr["ind"][mid_point[k]:]
            else:
                multi_list[k] = NSGAII.new_pop_ptr["ind"][mid_point[k]:mid_point[k+1]]
            proc = mp.Process(target=DWATutilities.CalculateObjectiveFunctions, name=str(k+1),
                                args=(multi_list[k], NSGAII.header_Obsdata, NSGAII.Selected_Func, NSGAII.parname, "NSGA-II-" + str(k+1), ChangedDWATdir[k], NSGAII.OBS_Date, NSGAII.TargetShed))
            print("core{0} start: calculating {1} population..".format(str(k+1), len(multi_list[k])))
            proc.start()
            procs.append(proc)

        coreCnt = 1
        collect_evaluations(procs, NSGAII.ChangedDWATdir, NSGAII.new_pop_ptr["ind"], i + 1,
                            DWATtxtinoutDirectory, "xbin", NSGAII.parname, NSGAII.Selected_Func)

        DWATutilities.rankcon(NSGAII.new_pop_ptr)
        # single core
        #k = 0
        #DWATutilities.CalculateObjectiveFunctions(NSGAII.new_pop_ptr, NSGAII.header_Obsdata, NSGAII.Selected_Func,NSGAII.FuncOptAvr,NSGAII.parname, i+1, ChangedDWATdir[k], NSGAII.begindate, NSGAII.enddate, NSGAII.ColumnNo, NSGAII.SubbasinPar, NSGAII.SubbasinNum);

        NSGAII.CreateParentPopulation(i+1) # Old and New populations goes throuth Elitism, crowding distances, nondominated sorting
        #and create the old population for next generation. Report is printed during this function process.
        i+=1

    nsga2utilities.ranking_report(DWATtxtinoutDirectory, NSGAII.nfunc, NSGAII.Selected_Func, NSGAII.parname)

    endtime = nsga2utilities.toc()

    Logfile = open(os.path.join(Logdirectory, "Log.txt"), "a")
    now = datetime.datetime.now()
    s = "%04d-%02d-%02d %02d:%02d:%02d" % (now.year, now.month, now.day, now.hour, now.minute, now.second)
    Logfile.write("{0}\t{1}\t{2}\n".format(s, "Running time: ", endtime))
    Logfile.close()

    print("The NSGA-II execution finished. Look at the results in NSGA2.OUT folder.")



if __name__ == "__main__":
    raise SystemExit("Use python model/run_geum.py --help.")
