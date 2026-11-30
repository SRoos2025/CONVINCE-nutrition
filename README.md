/>Explanation/guide for the coding for post-hoc analysis of CONVINCE
By Sanne Roos 

This is a post-hoc analysis of the CONVINCE trial. The aim of this study was to evaluate associations between nutritional markers and mortality, and to investigate whether high-volume haemodiafiltration reduces C-reactive protein or improves nutritional markers over time compared with high-flux haemodialysis. See also the corresponding publication for more context.
This readme section contains a summary what each code section does. 
In general: I have used R studio version 4.2.1 (R Core Team 2022). Above each code section (in the pacman_load), it is indicated which R packages are required.

**-0-nutritionConvince-datacleaning-lab**
In this script, general datacleaning is performed to make the database suitable for our analysis. 
1.	Make all variables lower case
2.	Make dataset from wide to long
3.	Creatinin has 3 seperate variables, one for each unit. Sometimes one of these units is missing but the other one is not. We try to complete creat micromol and if it is missing, we calculate it from the other units (mgl or mgdl) if these are not missing. We use following calculation factors: from mgL to micromol: multiply by 8.84017, from mgdL to micromol: multiply by 88.4017. 
4.	We do the same for urea: from mmolL to mgdL multiply by 6.006, from gLto mgdL multiply by 100. (Note: we convert to mgdL in stead of micromol which we used for creatinin. This makes calculating BUN easier).
5.	Some values are negative for example -99 in stead of NA, we fix this issue by replacing negative values by NA
6.	We calculate a new variable called BUN (blood urea nitrogen) which we get from dividing urea in mgdL by 2.1428. Reference for conversion value of 2.14: Tantray, Javeed & Mansoor, Sheikh & Choh Wani, Rasy & Nissa, Nighat. (2023). Estimation of blood urea. 10.1016/B978-0-443-19174-9.00009-X. 
Finally, we save this to file called: convince_data_long_nutrition.rds

**-1-nutritionConvince-dataprocessing**
In this script we do some additional data processing, we continue with the dataset as created in 0-nutritionConvince-datacleaning.
1.	Calculate variable nPCR, SCI and LTI. Calculate baseline variables for each row (we need to recalculate these after imputation, but for inspection we create them in our dataset which includes the missing values)
2.	Datacleaning: 
•	Some dates are noted as “2999-01-01” or “2666-01-01”. This is fixed with some general rules as described in the annotation of the code. 
3.	Make visit a time variable, calculate time from randomisation date (ran_date)
4.	Keep only the study visits where visit date is not missing. (only keep rows for valid visits for that patient). 
5.	Recalculate new Follow-up time and status variable (accounting for competing risks)
In the current database, status is death or alive at end of study. No competing risks. We want to censor if kidney transplantation occurs or death or quitting dialysis, as measurments will not occur anymore afterwards. In our case, if people are transplanted, nPCR will not be measured anymore. They are "dropped" for our outcome. But transplantation also affects nPCR/nutrtional status/ultrafiltration rate (other publication). 
Status is 1 if death occurs, 0 if patient is censored/alive at study end without ntx/quitting dialysis, 2 if transplantation occurs/quittind dialysis as a competing risk (note that in the final analysis, we take 2 and 1 together, and do not seperately take competing risk as a seperate outcome).
Currently, follow-up is until last monitored, patients were monitored until april 2023 (end of study). Note that this is different compared to our analysis as in CONVINCE, people were still followed after NTx to follow up for mortality (but we censor them for this analysis).
We save this file to convince_nutrition_1.rds

**-2-Convince-imputation**
For nPCR, complete case analysis would result in dropping 435 patients, imputation is therefore better. In this script, the imputation of the missing values is performed using a longitudianl model (using mice package). We continue with the dataset as created in 1-nutritionConvince-dataprocessing
1. for the prediction matrix we want the comorbidities to improve prediction for imputation. These are not filled in in this dataset (all NA). Therefore, we also load file CONVINCE_export_20230417.xlsx with comorbidity data and add this to our overall dataset.
2. Only one patient has visit 16, we will restrict analyses to visit 15.
3. we select variables of potential interest to predict missing variables. Note that we do not select calculated variables created in 1-nutritionConvince-dataprocessing (such as nPCR, UFR, LTI, SCI, BUN). It is better to recalculate them after imputating the variables that they consist of (such as kt/v etc).
4. We added name to the imputation model, which is the name of the center. This contains spaces, therefore we remove spaces from the variable name. 
5. We set hdf convective volume to 0 instead of NA for everyone on HD, otherwise the imputation model will estimate something for HD while it should all be 0. 
6. We set up the predictor Matrix. We see that there are 95 ranks (number of linearly independent columns), and 202 columns, meaning there are columns that are linearly dependent on another. Looking at the logged Events in mice object, we see that name is constant. However, with and without name gives same warnings. Leaving some variables out do not change the warnings. After we inspect the graphic plot later on after the imputation, the results look good. We ignore the warning.
7. We make vector nimp in which we define the variables that are predictive and that do not have to be imputated. We define dates. We define limp, the variables we want to impute (that go into the formula of nPCR, LTI, SCI, UFR). We set the variables that do not have to be imputated (including the dates) to 0 in the matrix. Cluster variable is set to -2, in our case we want the model to cluster for id.
8. We set the method for imputation for the variables of our interest to 2l.pmm, and for the dates we specify we do not use any method, so mice “knows” dates do not have to be imputed (otherwise it gives error because mice cannot impute dates).
9. We perform imputation with 10 datasets and 50 iterations.
After running the model with and without name in it, we get the same warnings of failed convergence. Thus, we keep name. 
NOTE: running the imputation results in several warnings regarding scaling, this does not effect the quality of imputation result, we ignore this.
We also get the message that model fails to converge in some of the iterations. Plotting the result shows random plots for imputation, means we are satisfied with the result.
We save this imputation result to “imputation_object.Rdata” and we turn it back into a dataframe and recalculate bmi, bun, npcr, sci, lti and ultrafiltration rate.
We save this to “imputed_data_convince.Rdata”

**3-Convince-IPCW**
In this script we perform inverse probability of censor weighting (IPCW), as informative censoring during follow-up occurs. We continue with the dataset created in 2-Convince-imputation
1. We only want to use the imputed datasets so we filter out the imputation 0 (with NA’s/missings in it).
2. We create a variable called inf_cens for informative censoring. The last row of each patient should be 1 if they stopped the study before the end for an informative reason. Stopping dialysis, kidney transplantation, clinical reasons, changed modality, patient decision or patient died are informative. (there are no more measurement points available and this is due to a reason that could have changed the nutritional value or UFR (other project) of interest). For example, patients with a worse nutritional status could die sooner and that could be the reason why they have no more npcr measurements. 
3. We recalculate baseline values for our mixed model later on, and we recalculate time as a continuous variable (time was not in the imputation process so we recalculate it).
4. Next, we want to inspect how many people have informative censoring at each point. It seems that at visit 15, no one has informative censoring. At each visit point, the amount of informative censoring is below 100. 
We save what we have so far to "data_unweighted.Rdata", because we will perform sensitivity analyses without IPCW as well.
5. we try to make a model across all visits, that predicts change of not being censored due to an informative reason. We estimate this based on clinical predictors. We calculate inverse probability ipcw. We see that after weighting, density curves show improved overlap. See also supplemental figure 1 of the publication. 
As the frequency of informative censoring was low, we also fit a generalized linear model per imputation but over all visits, and we perform sensitiviy analyses with that. 

**4-CONVINCE-nutrtition unweight**
In this script we perform linear mixed models (nutritional variables over time) and cox models (impact of nutritional markers on mortality) without IPCW incorportaed. We use “data_unweighted.Rdata” created in 3-IPCW script.
Part 1: linear mixed models to see if nutritional variables differ over time between HD and HDF 
1. We turn visit into a factor, to check if linear association is appropriate. Furthermore, each visit is about 3 months later for each patient +/- 1 or 2 weeks. Therefore, turn i tinto time in months, derived from the visit variable. 
2. we apply linear mixed models, using visit_time as a factor, with in the model the baseline nutritional variable, and we cluster for id. 
3. we perform this on each imputation and pool from package mice. (we also pooled manually, this resulted in same outcome so we continue in the rest of the script with automatic pooling (function pool) from the mice package). 
4. We plot the predicted values using ggpredict. 
Part 2: mortality association of the nutritional variables
#nutrition is not randomized, therefore we corrext in function cox_nutr for several confounding variables.
We apply both linear cox function (cox_nutr). But we also check for potential non-linear relationships with function cox_spline_nutr. we use natural splines in stead of penalised splines (penalised splines somehow did not work with weights, natural and penalised are similar). We let it choose knots automatically with 3 degrees of freedom. 
NOTE that we let the model center in the rubin_rule_cox_spline function, not in the cox function itself. As we want to center over the total pooled result and not per imputation (then each imputation could have a different center, we want one center for the plot). However, it is possible that that value does not exist exactly, which is why we use the approx function. See annotation of the code for further explanation.

 **4-CONVINCE-nutrtition weighted good**
 In this script we perform the analysis with IPCW fitted for each study visit and each imputation seperately. These are the main outcomes as presented in the manuscript. We use "data_weight_allvisits_imp.Rdata" created in 3-IPCW 
 For the LMM, we want to use weights but lmer or lme4 only has precision weights not leveled weights: https://american-institutes-for-research.github.io/WeMix/articles/Weighted_Linear_Mixed_Effects_Models.html, we note that svylme and svyglm are also options.
 1. we test all 3 to see if they give similar estimates. They do. However, svylme and svyglm do not seem to support time/visit as a categorical variable. So we choose WeMix. WeMix by default needs 2 weights, we only have one. So we set the other weight to 1 for everyone. Furthermore, the output is not tidy (no clear coefficient or standard deviation in the output). Therefore we have to do that ourselves with tidy output.
 -For the weighted cox model, we can still use the same model but we specify weights (cox can deal with a single weight) and robust standard errors
 

**5.2-CONVINCE-baseline-derivation.qmd**
In this script baseline characteristics are summarized for Table 1. 
First step is baseline derivation
1. We use the unimputed dataset (so we filter .imp=0 from “imputed_data_convince.Rdata”). We filter visit 0 to retrieve baseline information.
2. For baseline table, we selected some relevant aspects, and we will further refer to more complete baseline information in the original publication of the CONVINCE trial. For now, we selected
#general information:     "country", "sex", "age",
#vitals:    "sbp_pre", "dbp_pre", (blood pressure)
#dialysis information:     "dial_vintage" (how long they have been on dialysis), "ktv_pre" (Kt/V as measure of dialysis adequacy), "blood_flow" (in the vascular access), "uf_vol" (ultrafiltration volume),
#laboratory:    "creat_pre_umoll", "bun" (blood urea nitrogen), "crp_pre_mgdl", "hb_pre_mmoll", "urea_pre_mgdl", 
#variables of interest in analaysis nutrition:    "npcr", "lti", "sci", "bmi"
3. we plot histograms of each variable to inspect the normality, and then specify the variables which are not normally distributed. These will be represented as median with IQR.





