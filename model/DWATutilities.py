from dwat_objectives import DataArrange, KGE, evaluate
# Compute objective functions for DWAT candidates.
import os, math, sys, datetime, glob, subprocess

import numpy as np
# import ExtractRCH

#-------------------------------------------------------------------------------
#This functions will be used when ncons != 0 (number of Constraints is not zero).
#/*This also demarkates the different Pareto Fronts*/

#------------------------------------ Change parameter values-------------------------------------
# Map parameter values to model inputs.

def update_progress(job_title, number, popsize, Condition):
    if Condition == 0:
        FName = "SimSingle"
    elif Condition == 1:
        FName = "SimNormal"
    else:
        FName = "SimAbnormal"
    length = 20 # modify this to change the length
    progress = float(number) / float(popsize)
    block = int(round(length * progress))
    msg = "<{4}> Current: {0}, Popsize: {1}, [{2}] {3}%".format(job_title, popsize, "#"*block + "-"*(length-block), round(progress*100.0, 2), FName)
    if progress >= 1.0: msg += " DONE\r\n"
    print(msg)
    #sys.stdout.write(msg)
    #sys.stdout.flush()

def rankcon(population): #uses "indcmp3(ptr1,ptr2)" function
    #/*---* RANKING *---*/
    #/*Initializing the ranks to zero*/
    rnk = 0 ; #/*rank*/

    nondom = 0 ;#/*no of non dominated members*/
    maxrank1 = 0;#/*Max rank of the population*/

    #/*Initializing all the flags to 2*/
    popsize = len(population["ind"])
    j=0;
    while j < popsize:
        population["ind"][j]["flag"] = 2;
        j+=1

    k=0;
    while k < popsize:
        q = 0;
        j=0;
        while j < popsize:
            if (population["ind"][j]["flag"] != 1):break;
            j+=1
            #/*Break if all the individuals are assigned a rank*/
        if(j == popsize): break;

        rnk = rnk + 1;

        j=0;
        while j < popsize:
            if(population["ind"][j]["flag"] == 0): population["ind"][j]["flag"] = 2;
            j+=1
            #/*Set the flag of dominated individuals to 2*/

        i=0;
        while i < popsize:
            if(population["ind"][i]["flag"] != 1 and population["ind"][i]["flag"] != 0):
                j=0;
                while j < popsize:
                    #/*Select the other individual which has not got a rank*/
                    if( i!= j):
                        if(population["ind"][j]["flag"] != 1):
                            #/*Compare the two individuals for
                            #fitness*/
                            val = indcmp3(population,i,j); #/*value obtained after comparing two individuals*/

                            #/*VAL = 2 for dominated individual
                            #which rank to be given*/

                            #/*VAL = 1 for dominating individual
                            #which rank to be given*/

                            #/*VAL = 3 for non comparable
                            #individuals*/
                            if(val == 2):
                                population["ind"][i]["flag"] = 0;
                                #/* individual 1 is dominated */
                                break;
                            if(val == 1):
                                population["ind"][j]["flag"] = 0;
                                #/* individual 2 is dominated */
                            if(val == 3):
                                nondom+=1;
                                #/* individual 1 & 2 are
                                #non dominated */
                                if(population["ind"][j]["flag"] != 0):
                                    population["ind"][j]["flag"] = 3;

                    j+=1
                #/*loop over j ends*/
                if( j == popsize):
                    #/*Assign the rank and set the flag*/
                    population["ind"][i]["rank"] = rnk;
                    population["ind"][i]["flag"] = 1;
                    q+=1
            i+=1
            #/*Loop over flag check ends*/
        k+=1
        #/*Loop over i ends */
        population["rankno"][rnk-1] = q ;
    maxrank1 = rnk;

    #/*     Find Max Rank of the population    */
    i=0;
    while i < popsize:
        rnk = population["ind"][i]["rank"];
        if(rnk > maxrank1):maxrank1 = rnk;
        i+=1

    population["maxrank"] = maxrank1;

    return

def indcmp3(population,ii,jj):
    #/*Routine Comparing the two individuals*/
    nfunc = len(population["ind"][0]["fitness"])
    fit1=np.zeros(nfunc,float)
    fit2=np.zeros(nfunc,float)
    i=0;
    while i < nfunc:
        fit1[i] = population["ind"][ii]["fitness"][i]#*ptr1++; population["ind_ptr"] = population["ind"][i];ptr1 = population["ind_ptr"]["fitness"][0];
        fit2[i] = population["ind"][jj]["fitness"][i]#*ptr2++;population["ind_ptr"] = population["ind"][j];ptr2 = population["ind_ptr"]["fitness"][0];
        i+=1

    m = 0;
    n = 0;
    while(m < nfunc and fit1[m] <= fit2[m]):
        if(fit1[m]== fit2[m]): n+=1;
        m+=1;

    value = 0
    if(m == nfunc):
        if(n == nfunc): value = 3;
        else: value = 1;             #/*value = 1 for dominationg*/
    else:
        m = 0;
        n = 0;
        while(m < nfunc and fit1[m] >= fit2[m]):
            if(fit1[m]== fit2[m]): n+=1;
            m+=1;
        if(m == nfunc):
            if(n != nfunc):value = 2;   #/*value =  2 for dominated */
            else: value =3;
        else: value = 3;   #/*value = 3 for incomparable*/

    return value;
#-------------------------------------------------------------------------------



#-------------------------------------------------------------------------------
##Nash-Sutcliffe model efficiency coefficient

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
    numerator = np.sum(np.subtract(observed, predicted) ** 2)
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

def CalculateObjectiveFunctions(population, header_Obsdata, SelectedFunc, parname, generation, ChangedDWATdir, OBS_Date, TargetShed):

    os.chdir(ChangedDWATdir)
    # print(ChangedDWATdir)
    popsize = len(population)
    nchrom = len(population[0]["xbin"])

    ParameterValues=[]
    for i in range(popsize):
        ParameterValues.append(population[i]["xbin"]) #/* problem variables */

    outlets = list(header_Obsdata.keys())
    outlets.sort()
    for i in range(popsize): #population loop
        # print(ParameterValues[i])
        par_ValImet = {}
        for j in range(nchrom):
            par_ValImet[parname[j]] = float(ParameterValues[i][j])
        # print(par_ValImet)
        with open(os.path.join(ChangedDWATdir, f"{TargetShed}.tpl")) as DefaultFile:
            DefaultData = DefaultFile.read()

        #change parameter
        # valuelist = [1.59, 0.0048, 0.0542, 0.0185, 0.5, 0.0037, 0.0023]
        # k = 0
        for par in par_ValImet.keys():

            value = par_ValImet[par]
            # value = valuelist[k]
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
            # k += 1
        with open(os.path.join(ChangedDWATdir, "DWAT_in_temp.txt"), "w") as GeneratedFile:
            GeneratedFile.write(DefaultData)

        os.chdir(ChangedDWATdir)
        objectivefuncs, status = evaluate(
            ChangedDWATdir, str(TargetShed), OBS_Date, header_Obsdata[TargetShed], SelectedFunc, METRICS
        )
        population[i]["fitness"] = objectivefuncs
        with open(os.path.join(ChangedDWATdir, "model_result.txt"), "a") as result:
            result.write("{}\t{}\t{}\n".format(
                population[i]["number"], ",".join(map(str, objectivefuncs)), status
            ))
    #&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&&

    #/*---------------------------* RANKING *------------------------------*/
    #rankcon(population);
    return;
#-------------------------------------------------------------------------------
