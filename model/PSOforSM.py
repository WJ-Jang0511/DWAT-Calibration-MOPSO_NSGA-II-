from dwat_objectives import collect_evaluations, valid_fitness
import os
import shutil
import random, math
import numpy as np
import PSOutilities
import ObjectFunction as OF
import multiprocessing as mp
import sys

def nondominated_set(pop):
    pop = [candidate for candidate in pop if valid_fitness(candidate["fitness"])]
    nd = []
    for a in pop:
        dominated = False
        for b in pop:
            if dominates(b['fitness'], a['fitness']):
                dominated = True
                break
        if not dominated:
            nd.append(a)
    return nd

def pos_copy(x):
    # numpy array면 copy(), list면 [:]
    return x.copy() if hasattr(x, "copy") else x[:]

def average(values):
    if len(values) == 0:
        return None
    return sum(values, 0.0) / len(values)
_EPS = 1e-12

def dominates(fa, fb):
    """minimization 기준: fa가 fb를 Pareto 지배하면 True (<= 모두, < 하나 이상)"""
    le_all = True
    lt_any = False
    for a, b in zip(fa, fb):
        if a > b:
            le_all = False
            break
        if a < b:
            lt_any = True
    return le_all and lt_any

def update_archive(archive, cand):
    """
    cand = {"position": np.array/list, "fitness": list, "GenNo":..., "IterNo":...}
    - cand가 지배되면 버림
    - cand가 기존 해를 지배하면 기존 해 제거
    """
    if not valid_fitness(cand["fitness"]):
        return archive
    new_arch = []

    for s in archive:

        if all(abs(a - b) < 1e-15 for a, b in zip(s["fitness"], cand["fitness"])):
            return archive
        if dominates(s["fitness"], cand["fitness"]):
            return archive  # cand dominated
        if dominates(cand["fitness"], s["fitness"]):
            continue        # drop dominated s
        new_arch.append(s)
    new_arch.append(cand)
    return new_arch

def compute_crowding_distance(archive, n_obj):
    """archive 원소 dict에 'crowding' 키를 세팅."""
    n = len(archive)
    if n == 0:
        return
    for s in archive:
        s["crowding"] = 0.0
    if n <= 2:
        for s in archive:
            s["crowding"] = float("inf")
        return

    # objective 별로 정렬 후 거리 누적
    for m in range(n_obj):
        idx = sorted(range(n), key=lambda i: archive[i]["fitness"][m])
        fmin = archive[idx[0]]["fitness"][m]
        fmax = archive[idx[-1]]["fitness"][m]
        archive[idx[0]]["crowding"] = float("inf")
        archive[idx[-1]]["crowding"] = float("inf")
        denom = fmax - fmin
        if abs(denom) < _EPS:
            continue
        for k in range(1, n - 1):
            if math.isinf(archive[idx[k]]["crowding"]):
                continue
            prev_f = archive[idx[k - 1]]["fitness"][m]
            next_f = archive[idx[k + 1]]["fitness"][m]
            archive[idx[k]]["crowding"] += (next_f - prev_f) / denom

def prune_archive_by_crowding(archive, max_size, n_obj):
    """archive 크기가 max_size 초과 시 crowding이 작은 것부터 제거."""
    if len(archive) <= max_size:
        return archive
    compute_crowding_distance(archive, n_obj)
    # crowding 큰 순으로 유지
    archive = sorted(archive, key=lambda s: s.get("crowding", 0.0), reverse=True)
    return archive[:max_size]

def select_leader_by_crowding(archive, n_obj, tournament_k=2):
    """
    leader 선택: 군집거리 큰 해를 선호(이진 토너먼트 권장).
    """
    if not archive:
        return None
    compute_crowding_distance(archive, n_obj)
    if len(archive) == 1:
        return archive[0]

    # tournament
    best = None
    for _ in range(tournament_k):
        cand = random.choice(archive)
        if best is None:
            best = cand
        else:
            cb = best.get("crowding", 0.0)
            cc = cand.get("crowding", 0.0)
            if cc > cb:
                best = cand
            elif cc == cb and random.random() < 0.5:
                best = cand
    return best

class EIEL:
    def __init__(self, Fdir, Cdir, TargetShed, Outlet_name):

        PSOdef = os.path.join(Fdir, "PSO.def")
        PSOpardef = os.path.join(Fdir, "PSO_par.def")
        observed_txt = os.path.join(Fdir,"OBS_" + str(TargetShed) + ".TXT") ##

        # read PSOdef
        f = open(PSOdef, "r")
        lines = f.readlines()
        MaxIter = int(lines[1].split()[1])
        PopSize = int(lines[2].split()[1])
        nVar = int(lines[3].split()[1])
        Selected_Func = lines[4].split()[1].split("|")  # FuncOpt
        FuncOpt = len(Selected_Func)
        f.close()

        # read PSOpardef
        f = open(PSOpardef, "r")
        lines = f.readlines()
        nPar = 0
        for i in range(1,len(lines)):
            if lines[i][0]=="\n" or lines[i][0]=="-":
                break
            nPar = i #no. of binary-coded variables (--number of parameters--)
        if nPar <= 0:
            sys.exit("ERROR: 'PSO_par.def' files does not have prameters (or paramters doesn't start with 'a','r' or 'v')")

        lim_b = []
        parname = []
        for i in range(nPar):
            parname.append(lines[i+1].split()[0])
            lim_b.append([float(lines[i+1].split()[1]), float(lines[i+1].split()[2])]) #lower & the upper limits of the %d variable\n"%(i+1)
        f.close()

        # read observed_rch.txt
        try:
            with open(observed_txt, "r") as f:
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
        except:
            sys.exit("ERROR: Check the 'OBS_" + str(TargetShed) + ".TXT' file")
        # "YYYY-MM-DD"

        self.parname = parname
        self.MaxIter = MaxIter
        self.PopSize = PopSize
        self.nVar = nVar
        self.Selected_Func = Selected_Func
        self.nPar = nPar
        self.FuncOpt = FuncOpt
        self.lim_b = lim_b
        self.TargetShed = TargetShed
        self.OBS_Date = OBS_Date
        # self.nfunc = nfunc
        self.Fdir = Fdir
        self.Cdir = Cdir
        self.header_Obsdata = header_Obsdata
        self.begindate = begindate
        self.enddate = enddate
        # self.ColumnNo = ColumnNo
        self.gbest = PSOutilities.CreateGlobalPopulation(self.FuncOpt)
        self.tbest = PSOutilities.CreateGlobalPopulation(self.FuncOpt)
        self.old_pop_ptr = PSOutilities.CreateDefaultPopulation(self.PopSize, self.nPar, self.FuncOpt)
        self.Outlet_name = Outlet_name
        # Crowding distance.
        self.archive = []
        self.rep_max = max(50, self.PopSize)  # repository 최대 크기(원하면 고정값으로)

    def CreateInitialPopulation(self):
        gbest = self.gbest
        tbest = self.tbest
        old_pop_ptr = self.old_pop_ptr
        os.makedirs(os.path.join(self.Fdir, self.TargetShed + "_PSO.OUT"), exist_ok=True)

        Initialpop = PSOutilities.CreateDefaultPopulation(self.PopSize, self.nPar, self.FuncOpt)
        positionsample = []
        for j in range(len(self.lim_b)):
            LowBound = self.lim_b[j][0]
            UpBound = self.lim_b[j][1]
            parVals = np.random.uniform(LowBound, UpBound, self.nVar + 1)  # <- random algorithm change
            positionsample.append(parVals)

        for i in range(self.PopSize):
            for j in range(self.nPar):
                rndinteger = int(round(self.nVar * random.random(), 0))
                Initialpop['ind'][i]['position'][j] = positionsample[j][rndinteger]
            # Initialpop['ind'][i]['best_position'] = Initialpop['ind'][i]['position'][:]
            Initialpop['ind'][i]['best_position'] = pos_copy(Initialpop['ind'][i]['position'])

        ## Multi-process module Start
        mid_point = [int((self.PopSize / len(self.Cdir)) * k) for k in range(len(self.Cdir))]

        procs = []
        multi_list = []
        for k in range(len(mid_point)):
            multi_list.append([])
            if k == len(mid_point) - 1:
                multi_list[k] = Initialpop["ind"][mid_point[k]:]
            else:
                multi_list[k] = Initialpop["ind"][mid_point[k]:mid_point[k + 1]]

            proc = mp.Process(target=OF.CalculateObjectiveFunctions,
                              name=str(k + 1),
                              args=(multi_list[k], self.header_Obsdata,
                                    self.Selected_Func, self.parname, "MOPSO_" + str(k + 1),
                              self.Cdir[k], self.OBS_Date, self.TargetShed, self.Outlet_name))
            print("core{0} start: calculating {1} population..".format(str(k + 1), len(multi_list[k])))
            proc.start()
            procs.append(proc)
        coreCnt = 1

        collect_evaluations(procs, self.Cdir, Initialpop["ind"], 0, self.Fdir,
                            "position", self.parname, self.Selected_Func)

        archive = []  # 초기 archive
        for ii in range(self.PopSize):
            # 초기 pbest fitness 세팅(기존 코드 유지)
            Initialpop['ind'][ii]['best_fitness'] = Initialpop['ind'][ii]['fitness'][:]

            cand = {
                "position": pos_copy(Initialpop['ind'][ii]['position']),
                "fitness": Initialpop['ind'][ii]['fitness'][:],
                "GenNo": ii,
                "IterNo": "Initial"
            }
            #
            # cand = {
            #     "position": Initialpop['ind'][ii]['position'][:],
            #     "fitness": Initialpop['ind'][ii]['fitness'][:],
            #     "GenNo": ii,
            #     "IterNo": "Initial"
            # }
            archive = update_archive(archive, cand)

        archive = prune_archive_by_crowding(archive, self.rep_max, self.FuncOpt)
        leader = select_leader_by_crowding(archive, self.FuncOpt, tournament_k=2)

        # leader를 gbest로 사용(PSO 속도 업데이트가 이 값을 사용)
        # gbest['position'] = leader['position']
        # gbest['fitness'] = leader['fitness']
        gbest['position'] = pos_copy(leader['position'])
        gbest['fitness'] = leader['fitness'][:]
        gbest['GenNo'] = leader['GenNo']
        gbest['IterNo'] = leader['IterNo']

        tbest['position'] = pos_copy(leader['position'])
        tbest['fitness'] = leader['fitness'][:]
        tbest['GenNo'] = leader['GenNo']
        tbest['IterNo'] = leader['IterNo']

        # (선택) tbest는 “보고용”으로만 남기고 싶으면 평균/ASF 등으로 따로 뽑아도 되지만,
        # 다목적에서는 tbest를 알고리즘 의사결정에 쓰지 않는 걸 권장.
        self.archive = archive

        # stand = np.complex128("inf")
        # for ii in range(self.PopSize):
        #     Cnt = 0
        #     Mean = 0
        #     Initialpop['ind'][ii]['best_fitness'] = Initialpop['ind'][ii]['fitness'][:]
        #     for jj in range(self.FuncOpt):
        #         if Initialpop['ind'][ii]['fitness'][jj] < gbest['fitness'][jj]:
        #             Cnt += 1
        #         Mean += Initialpop['ind'][ii]['fitness'][jj]
        #     Mean = Mean / self.FuncOpt
        #     if Cnt == self.FuncOpt:
        #         gbest['position'] = Initialpop['ind'][ii]['position']
        #         gbest['fitness'] = Initialpop['ind'][ii]['fitness']
        #         gbest['GenNo'] = ii
        #         gbest['IterNo'] = "Initial"
        #     if Mean < stand:
        #         tbest['position'] = Initialpop['ind'][ii]['position']
        #         tbest['fitness'] = Initialpop['ind'][ii]['fitness']
        #         tbest['GenNo'] = ii
        #         tbest['IterNo'] = "Initial"
        #         stand = Mean

        PSOutilities.report(Initialpop, "Initial", self.MaxIter, self.Fdir, self.parname, self.Selected_Func, self.TargetShed)

        print('Best fitness = {2} of Iteration: {0}-{1} '.format(gbest['IterNo'], gbest['GenNo'], gbest['fitness']));
        # print('Best fitness = {2} of Iteration: {0}-{1} '.format(tbest['IterNo'], tbest['GenNo'], tbest['fitness']));
        self.old_pop_ptr = Initialpop
        self.gbest = gbest
        self.tbest = tbest

def PSO(self, w=0.7298, c1=1.4962, c2=1.4962, wdamp=1.0):

    old_pop_ptr = self.old_pop_ptr
    gbest = self.gbest
    tbest = self.tbest
    lim_b = self.lim_b
    nPar = self.nPar

    VarMin = []
    VarMax = []
    for i in range(0, len(lim_b)):
        VarMin.append(lim_b[i][0])
        VarMax.append(lim_b[i][1])

    for it in range(0, self.MaxIter):
        generation = it + 1
        for i in range(0, self.PopSize):
            old_pop_ptr['ind'][i]['velocity'] = w * old_pop_ptr['ind'][i]['velocity'] \
                                                + c1 * np.random.rand(nPar) * (old_pop_ptr['ind'][i]['best_position'] -
                                                                               old_pop_ptr['ind'][i]['position']) \
                                                + c2 * np.random.rand(nPar) * (
                                                            gbest['position'] - old_pop_ptr['ind'][i]['position']);

            old_pop_ptr['ind'][i]['position'] += old_pop_ptr['ind'][i]['velocity'];
            old_pop_ptr['ind'][i]['position'] = np.maximum(old_pop_ptr['ind'][i]['position'], VarMin);
            old_pop_ptr['ind'][i]['position'] = np.minimum(old_pop_ptr['ind'][i]['position'], VarMax);
        ## Multi-process module Start

        mid_point = [int((self.PopSize / len(self.Cdir)) * k) for k in range(len(self.Cdir))]

        procs = []
        multi_list = []
        for k in range(len(mid_point)):
            multi_list.append([])
            if k == len(mid_point) - 1:
                multi_list[k] = old_pop_ptr["ind"][mid_point[k]:]
            else:
                multi_list[k] = old_pop_ptr["ind"][mid_point[k]:mid_point[k + 1]]

            proc = mp.Process(target=OF.CalculateObjectiveFunctions,
                              name=str(k + 1),
                              args=(multi_list[k], self.header_Obsdata,
                                    self.Selected_Func, self.parname, "MOPSO_" + str(k + 1),
                                    self.Cdir[k], self.OBS_Date, self.TargetShed, self.Outlet_name))
            print("core{0} start: calculating {1} population..".format(str(k + 1), len(multi_list[k])))
            proc.start()
            procs.append(proc)
        coreCnt = 1

        collect_evaluations(procs, self.Cdir, old_pop_ptr["ind"], it + 1, self.Fdir,
                            "position", self.parname, self.Selected_Func)
        ###
        # 구버전 OF.CalculateObjectiveFunctions(old_pop_ptr, self.header_Obsdata, self.Selected_Func, self.parname, generation, self.Fdir, self.MaxIter)
        ###

        archive = getattr(self, "archive", [])
        rep_max = getattr(self, "rep_max", max(50, self.PopSize))

        pbest_updates = 0
        for ii in range(self.PopSize):
            f_new = old_pop_ptr['ind'][ii]['fitness']
            f_best = old_pop_ptr['ind'][ii]['best_fitness']

            # pbest 갱신: "모든 목적함수 동시 개선" 대신 dominance로(권장)
            if dominates(f_new, f_best):
                # old_pop_ptr['ind'][ii]['best_position'] = old_pop_ptr['ind'][ii]['position'][:]
                old_pop_ptr['ind'][ii]['best_position'] = pos_copy(old_pop_ptr['ind'][ii]['position'])
                old_pop_ptr['ind'][ii]['best_fitness'] = f_new[:]
                pbest_updates += 1

            # archive는 현재 position 기준으로 갱신(원하면 best_position 기준으로 넣어도 됨)
            # cand = {
            #     "position": old_pop_ptr['ind'][ii]['position'][:],
            #     "fitness": f_new[:],
            #     "GenNo": ii,
            #     "IterNo": generation
            # }
            cand = {
                "position": pos_copy(old_pop_ptr['ind'][ii]['position']),
                "fitness": f_new[:],
                "GenNo": ii,
                "IterNo": generation
            }

            archive = update_archive(archive, cand)

        # archive 크기 제한 + crowding 기반 leader 선정
        archive = prune_archive_by_crowding(archive, rep_max, self.FuncOpt)
        leader = select_leader_by_crowding(archive, self.FuncOpt, tournament_k=2)

        gbest['position'] = pos_copy(leader['position'])
        gbest['fitness'] = leader['fitness'][:]
        gbest['GenNo'] = leader['GenNo']
        gbest['IterNo'] = leader['IterNo']

        tbest['position'] = pos_copy(leader['position'])
        tbest['fitness'] = leader['fitness'][:]
        tbest['GenNo'] = leader['GenNo']
        tbest['IterNo'] = leader['IterNo']

        self.archive = archive

        #
        # stand = average(tbest['fitness'])
        # for ii in range(self.PopSize):
        #     Cnt = 0
        #     BCnt = 0
        #     Mean = 0
        #     for jj in range(self.FuncOpt):
        #         if old_pop_ptr['ind'][ii]['fitness'][jj] < old_pop_ptr['ind'][ii]['best_fitness'][jj]:
        #             Cnt += 1
        #         Mean += old_pop_ptr['ind'][ii]['fitness'][jj]
        #     Mean = Mean / self.FuncOpt
        #     if Cnt == self.FuncOpt:
        #         old_pop_ptr['ind'][ii]['best_position'] = old_pop_ptr['ind'][ii]['position'][:]
        #         old_pop_ptr['ind'][ii]['best_fitness'] = old_pop_ptr['ind'][ii]['fitness'][:]
        #         for jj in range(self.FuncOpt):
        #             if old_pop_ptr['ind'][ii]['best_fitness'][jj] < gbest['fitness'][jj]:
        #                 BCnt += 1
        #         if BCnt == self.FuncOpt:
        #             gbest['position'] = old_pop_ptr['ind'][ii]['position']
        #             gbest['fitness'] = old_pop_ptr['ind'][ii]['fitness']
        #             gbest['GenNo'] = ii
        #             gbest['IterNo'] = generation
        #     if Mean < stand:
        #         tbest['position'] = old_pop_ptr['ind'][ii]['position']
        #         tbest['fitness'] = old_pop_ptr['ind'][ii]['fitness']
        #         tbest['GenNo'] = ii
        #         tbest['IterNo'] = generation
        #         stand = Mean
        w *= wdamp;

        PSOutilities.report(old_pop_ptr, generation, self.MaxIter, self.Fdir, self.parname, self.Selected_Func, self.TargetShed)

        # Selected_Func = self.Selected_Func
        # Function_list = ['PB', 'APB', 'BIAS', 'RMSE', 'MAE', '1 - NSE', '1 - mNSE', '1 - rNSE', '1 - LogNSE', '1 - R^2', '1 - IOA', 'TF']
        #
        # dummyline = ""
        # for ii in range(len(Selected_Func)):
        #     dummyline += str(Function_list[int(Selected_Func[ii])]) + " | "

        print ("")
        leader_cd = leader.get("crowding", float("nan")) if leader is not None else float("nan")

        print(f"Iter {generation}: leader fitness={gbest['fitness']}, crowding={leader_cd:.4f}, "
              f"pbest updates={pbest_updates}/{self.PopSize}, archive size={len(self.archive)}")

        cur_nd = nondominated_set(old_pop_ptr['ind'])
        print(f"Iter {generation}: current ND size={len(cur_nd)}, archive size={len(self.archive)}")

        print('Best fitness = {2} of Iteration: {0}-{1} '.format(gbest['IterNo'], gbest['GenNo'], gbest['fitness']));
        print ("")

    PSOutilities.ranking_report(self.Fdir, self.FuncOpt, self.Selected_Func, self.parname, self.TargetShed)

