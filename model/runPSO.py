# run file
import PSOforSM
import os
import ObjectFunction as OF
import PSOutilities
import datetime
import glob


def PSOalgorithm(Fdir, CoreCnt, TargetShed, Outlet_name):

    Cdir = PSOutilities.making_backup(Fdir, CoreCnt, TargetShed) #Backup folder list

    os.chdir(Fdir)

    Logdirectory = os.path.dirname(Fdir)

    PSOutilities.tic()

    EIEL = PSOforSM.EIEL(Fdir, Cdir, TargetShed, Outlet_name)

    EIEL.CreateInitialPopulation()

    print('Running MOPSO ...')
    PSOforSM.PSO(EIEL, w=0.9, c1=1.2, c2=1.2, wdamp=0.9)
    print()
    endtime = PSOutilities.toc()
    print()

    Logfile = open(os.path.join(Logdirectory, TargetShed + "_Log.txt"), "a")
    now = datetime.datetime.now()
    s = "%04d-%02d-%02d %02d:%02d:%02d" % (now.year, now.month, now.day, now.hour, now.minute, now.second)
    Logfile.write("{0}\t{1}\t{2}\n".format(s, "Running time: ", endtime))
    Logfile.close()

if __name__ == "__main__":
    raise SystemExit("Use python model/run_geum.py --help.")
