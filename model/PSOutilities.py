from dwat_objectives import valid_fitness
import numpy as np
import time, math, sys, os
import ObjectFunction as OF
import shutil
from operator import itemgetter, attrgetter

def CreateDefaultPopulation(popsize, nVar, nfunc):
    pop = {}
    pop["ind"] = []     # /*Different Individuals*/
    for i in range(popsize):
        indvdl = {}
        indvdl['number'] = i
        indvdl['position'] = np.zeros(nVar, float)  # /*number of variable*/
        indvdl['velocity'] = np.zeros(nVar, float)  #
        indvdl['best_position'] = np.zeros(nVar, float)
        indvdl['best_fitness'] = np.zeros(nfunc, float)
        indvdl['fitness'] = np.zeros(nfunc, float) # /*Fitness values */
        pop['ind'].append(indvdl)
    return pop
def CreateGlobalPopulation(nfunc):
    gbest = {'position': None, 'GenNo': None, 'IterNo': None}  # , 'fitness': [np.inf * nfunc]
    gbest['fitness'] = []
    for i in range(nfunc):
        gbest['fitness'].append(np.inf)
    return gbest

def report(population, igen, ngen, Fdir, parname, Selected_Func, TargetShed):

    outcsvfile = open(os.path.join(Fdir, TargetShed + "_PSO.OUT", TargetShed + "output.csv"), "a")

    popsize = len(population['ind'])
    nPar = len(population['ind'][0]['position'])
    nfunc = len(population['ind'][0]['fitness'])

    outcsvfile.writelines("Generation No. {0} of {1}\n".format(str(igen), str(ngen)))

    Function_list = ['1-R2', '1-mR2', '1-NSE', '1-mNSE', '1-KGE', 'PBIAS', 'RMSE', 'MAE', 'SSQR', 'x2', '1-IOA']

    Objective_iter = nfunc / len(Selected_Func)
    # T_Selected_Fuc = Selected_Func * Objective_iter

    t1 = ""
    for e in parname:
        t1 += "," + (str(e).split("P_")[1])

    t2 = ""
    for i in range(0, len(Selected_Func)):
        t2 += "," + str(Function_list[int(Selected_Func[i])])

    outcsvfile.writelines("PopulationNo." + t1 + t2 + "\n")

    i = 0
    while i < popsize:
        outcsvfile.write(str(i))

        ptr1 = population['ind'][i]['position']
        fptr = population['ind'][i]['fitness']

        j = 0
        while j < nPar:
            outcsvfile.writelines(",%f" % ptr1[j])
            j += 1

        k = 0
        while k < nfunc:
            outcsvfile.writelines(",%.4f" % fptr[k])
            k += 1

        outcsvfile.writelines("\n")
        i += 1

    if igen == ngen:
        outcsvfile.writelines("The end.\n")

    outcsvfile.close()
    return

def ranking_report(Fdir, nfunc, Selected_Func, parname, TargetShed):
    outputcsvfile = os.path.join(Fdir, TargetShed + "_PSO.OUT", TargetShed + "output.csv")
    outcsvfile = open(outputcsvfile, "r")
    lines = outcsvfile.read().splitlines()
    data = []
    for i in range(len(lines)):
        if not len(lines[i].split(",")[0]) > 5:
            data.append(list(map(float,lines[i].split(","))))
    outcsvfile.close()

    Function_list = ['1-R2', '1-mR2', '1-NSE', '1-mNSE', '1-KGE', 'PBIAS', 'RMSE', 'MAE', 'SSQR', 'x2', '1-IOA']
    Objective_iter = len(Selected_Func)
    # T_Selected_Fuc = Selected_Func * Objective_iter

    if Objective_iter == 1:
        sorted_data = sorted(data, key=itemgetter(-1), reverse=False)
    elif Objective_iter == 2:
        sorted_data = sorted(data, key=itemgetter(-2, -1), reverse=False)
    else:
        sorted_data = sorted(data, key=itemgetter(-3, -2, -1), reverse=False)

    ranking = [row for row in sorted_data if valid_fitness(row[-Objective_iter:])][:20]

    rankingfile = os.path.join(Fdir, TargetShed + "_PSO.OUT", TargetShed + "rank.csv")
    rankfile = open(rankingfile, "w")
    t1 = ""
    for e in parname:
        t1 += "," + (str(e).split("P_")[1])

    t2 = ""
    for i in range(0, len(Selected_Func)):
        t2 += "," + str(Function_list[int(Selected_Func[i])])

    rankfile.writelines("Rank." + t1 + t2 + "\n")

    for i in range(0, len(ranking)):
        rankfile.writelines(str(i+1) + "," + ",".join(str(ranking[i][k]) for k in range(1, len(ranking[i]))) + "\n")
    rankfile.close()
def tic():
    global startTime_for_tictoc
    startTime_for_tictoc = time.time()
def toc():
    if 'startTime_for_tictoc' in globals():
        dt = math.floor(100*(time.time() - startTime_for_tictoc))/100.;
        print('Elapsed time is {} second(s).'.format(dt));
        return dt
    else:
        print('Start time not set. You should call tic before toc.');

def making_backup(srcdir, CoreCnt,TargetShed):
    dstdir = []
    for i in range(CoreCnt):
        dstdir.append(os.path.join(srcdir, TargetShed + "_backup" + str(i)))

        os.makedirs(dstdir[i], exist_ok=False)

        for file in os.listdir(srcdir):
            file_path = os.path.join(srcdir, file)
            if os.path.isfile(file_path):
                shutil.copy(file_path, dstdir[i])
    return dstdir
