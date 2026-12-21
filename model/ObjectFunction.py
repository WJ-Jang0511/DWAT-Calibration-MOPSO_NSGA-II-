from dwat_objectives import DataArrange, KGE, evaluate
import os, math
import time, sys
import numpy as np
import subprocess
import shutil
# import ExtractRCH
import glob

def update_progress(job_title, number, popsize, MaxIter):
    length = 20 # modify this to change the length
    progress = float(number) / float(popsize)
    block = int(round(length * progress))
    msg = "\rType: UFLOW, Current: {0}, Popsize: {1}, Maxiter:{2} [{3}] {4}%".format(job_title, popsize, MaxIter, "#"*block + "-"*(length-block), round(progress*100.0, 2))
    if progress >= 1.0: msg += " DONE\r\n"
    sys.stdout.write(msg + "\n")

def is_digit(str):
    try:
        tmp = float(str)
        return True
    except ValueError: return False

def filter_nan(o,s):
    """
    this functions removed the data from simulated and observed data
    whereever the observed data contains nan
    this is used by all other functions, otherwise they will produce nan as output
    """
    #data = np.array([s.flatten(),o.flatten()])
    #data = np.transpose(data)
    #data = data[~np.isnan(data).any(1)]
    #return data[:,0],data[:,1]  # taking all rows (:) but keeping the second column (0, 1)
    x = []
    y = []
    for length in range(0, len(o)):
        if np.isnan(o[length]) == False:
            x.append(o[length])
            y.append(s[length])
    #print x[1:10], y[1:10]
    return x,y

def COD(observed, predicted):
    # coefficient_of_determination

    # mean_observed = np.mean(observed)
    # SST = np.sum((observed-mean_observed)**2)
    # SSR = np.sum(np.subtract(observed,predicted)**2)
    #
    # r_squared = 1 - (SSR/SST)
    # if not 0 < r_squared < 1:
    #     r_squared = 0

    r_squared = (np.corrcoef(observed, predicted)[0, 1]) ** 2

    return r_squared

def mCOD(observed, predicted):
    # modified_coefficient_of_determination

    baseline = np.mean(observed)
    numerator = np.sum(np.subtract(observed,predicted) ** 2)
    denominator = np.sum((observed - baseline) ** 2)

    m_r_squared = 1 - (numerator / denominator)

    if not 0 < m_r_squared < 1:
        m_r_squared = 0

    return m_r_squared

def NSE(observed, predicted):
    # nash_sutcliffe_efficiency

    mean_observed = np.mean(observed)
    numerator = np.sum(np.subtract(observed,predicted) ** 2)
    denominator = np.sum((observed - mean_observed) ** 2)

    nse = 1 - (numerator / denominator)
    return nse

def mNSE(observed, predicted):
    # modified_nash_sutcliffe_efficiency

    mean_observed = np.mean(observed)
    numerator = np.sum(np.subtract(observed,predicted) ** 2)
    denominator = np.sum((observed - mean_observed) ** 2)
    mean_relative_error = np.sum(np.subtract(observed,predicted) / mean_observed) ** 2

    mod_nse = 1 - (numerator / denominator) / mean_relative_error
    return mod_nse

def PBIAS(observed, predicted):
    # percent_bias

    bias = np.sum(np.subtract(predicted,observed)) * 100 / np.sum(observed)
    return bias

def RMSE(observed, predicted):
    # root_mean_square_error

    mse = np.mean(np.subtract(observed,predicted)**2)
    rmse = np.sqrt(mse)
    return rmse

def MAE(observed, predicted):
    #mean_absolute_error

    absolute_errors = np.abs(np.subtract(observed,predicted))
    mae = np.mean(absolute_errors)
    return mae

def SSQR(observed, predicted):
    #ranked_sum_of_squared_residuals

    residuals = np.subtract(observed,predicted)
    sorted_residuals = np.sort(np.abs(residuals))
    ranked_sum = np.sum(sorted_residuals**2)
    return ranked_sum

def chi_squared(observed, predicted):
    squared_residuals = np.subtract(observed,predicted)**2
    chi_squared_value = np.sum(squared_residuals / predicted)
    return chi_squared_value

def IOA(observed, predicted):
    # index_of_agreement

    mean_observed = np.mean(observed)
    numerator = np.sum(np.subtract(observed,predicted) ** 2)
    denominator = np.sum(np.sum(np.abs(predicted - mean_observed), np.abs(observed - mean_observed)) ** 2)

    ioa = 1 - (numerator / denominator)
    return ioa


METRICS = {
    "0": (COD, lambda x: 1 - x),
    "1": (mCOD, lambda x: 1 - x),
    "2": (NSE, lambda x: 1 - x),
    "3": (mNSE, lambda x: 1 - x),
    "4": (KGE, lambda x: 1 - x),
    "5": (PBIAS, abs),
    "6": (RMSE, float),
    "7": (MAE, float),
    "8": (SSQR, float),
    "9": (chi_squared, float),
    "10": (IOA, lambda x: 1 - x),
}

def CalculateObjectiveFunctions(population, header_Obsdata, SelectedFunc, parname, generation, Cdir, OBS_Date, TargetShed, Outlet_name):

    os.chdir(Cdir)

    popsize = len(population)
    nPar = len(population[0]['position'])

    ParameterValues = []
    for i in range(popsize):
        ParameterValues.append(population[i]['position'])

    headers = list(header_Obsdata.keys())
    headers.sort()

    for i in range(popsize):
        modelinf = open(os.path.join(Cdir, "model.in"), "w")
        writeline = ''
        for j in range(nPar):
            writeline += parname[j] + '\t' + str(ParameterValues[i][j]) + '\n'
        modelinf.writelines(writeline)
        modelinf.close()

        par_Vallmet = {}
        par_f = open(os.path.join(Cdir, "model.in"), "r")
        par_lines = par_f.readlines()

        for par_line in par_lines:
            if par_line == "\n":
                break
            par_columns = par_line.split("\n")[0].split("\t")
            par = par_columns[0]
            value = float(par_columns[1])
            par_Vallmet[par] = [value]
        par_f.close()

        with open(os.path.join(Cdir, f"{TargetShed}.tpl")) as DefaultFile:
            DefaultData = DefaultFile.read()

        ####

        for par in par_Vallmet.keys():
            value = par_Vallmet[par][0]
            # print(par, value)
            if par == "P_riv_th":
                value = value * 1000
                DefaultData = DefaultData.replace("# P_riv_th #", str(round((value), 7)))
                # print("P_riv_th : ", "%.5e" % value)

            if par == "P_ku_riv":
                DefaultData = DefaultData.replace("# P_ku_riv #", str(round((value), 7)))
                # print("P_ku_riv : ", "%.5e" % value)

            if par == "P_aqf_S":
                DefaultData = DefaultData.replace("# P_aqf_S #", str(round((value), 7)))
                # print("P_aqf_S : ", "%.5e" % value)

            if par == "P_soil_th":
                value = value * 1000
                DefaultData = DefaultData.replace("# P_soil_th #", str(round((value), 7)))
                # print("P_soil_th : ", "%.5e" % value)

            if par == "P_theta_s":
                DefaultData = DefaultData.replace("# P_theta_s #", str(round((value), 7)))
                # print("P_theta_s : ", "%.5e" % value)

            if par == "P_ks_per":
                DefaultData = DefaultData.replace("# P_ks_per #", str(round((value), 7)))
                # print("P_ks_per : ", "%.5e" % value)

            if par == "P_ksi_per":
                DefaultData = DefaultData.replace("# P_ksi_per #", str(round((value), 7)))
                # print("P_ksi_per : ", "%.5e" % value)

            if par == "P_soil_thp":
                DefaultData = DefaultData.replace("# P_soil_thp #", str(round((value), 7)))
                # print("P_soil_thp : ", "%.5e" % value)

            if par == "P_soil_r":
                DefaultData = DefaultData.replace("# P_soil_r #", str(round((value), 7)))
                # print("P_soil_r : ", "%.5e" % value)

            if par == "P_soil_w":
                DefaultData = DefaultData.replace("# P_soil_w #", str(round((value), 7)))
                # print("P_soil_w : ", "%.5e" % value)

            if par == "P_soil_fc":
                DefaultData = DefaultData.replace("# P_soil_fc #", str(round((value), 7)))
                # print("P_soil_fc : ", "%.5e" % value)

            if par == "P_soil_psi":
                DefaultData = DefaultData.replace("# P_soil_psi #", str(round((value), 7)))
                # print("P_soil_psi : ", "%.5e" % value)

        with open(os.path.join(Cdir, "DWAT_in_temp.txt"), "w") as GeneratedFile:
            GeneratedFile.write(DefaultData)
            ####

        objectivefuncs, status = evaluate(
            Cdir, str(TargetShed), OBS_Date, header_Obsdata[TargetShed], SelectedFunc, METRICS
        )
        population[i]["fitness"] = objectivefuncs
        with open(os.path.join(Cdir, "model_result.txt"), "a") as result:
            result.write("{}\t{}\t{}\n".format(
                population[i]["number"], ",".join(map(str, objectivefuncs)), status
            ))
