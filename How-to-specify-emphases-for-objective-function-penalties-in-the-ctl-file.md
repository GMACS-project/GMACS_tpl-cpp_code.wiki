Emphasis factors for a number of objective function components are given in the final section of a GMACS ctl, which looks something like the following example from a Tanner crab model:


```
## ==================================================================================== ##
## EMPHASIS FACTORS                                                                     ##
## ==================================================================================== ##

1.0000 # Emphasis on tagging data [tag_emphasis]

# Emphasis on Catch: (by catch dataframes) [catch_emphasis(1,nCatchDF)]
 100.0000 #--TCF retained catch
   1.0000 #--TCF total catch males
   1.0000 #--TCF total catch females
   1.0000 #--SCF males
   1.0000 #--SCF females
   1.0000 #--RKF males 
   1.0000 #--RKF females
   1.0000 #--GFA combined

## Weights for penalties 1, 11, and 12 below (1 line / fleet) [Penalty_Fdevs(1,nfleets,1,4)]
#   Mean_M_fdevs | Mean_F_fdevs |  Ann_M_fdevs |  Ann_F_fdevs     (M - males; F - females)
      1.0000         0.1000         0.0000         0.0000 # TCF
      1.0000         0.1000         0.0000         0.0000 # SCF
      1.0000         0.1000         0.0000         1.0000 # RKF
      1.0000         0.1000         0.0000         0.0000 # GFA
      0.0000         0.0000         0.0000         0.0000 # NMFS
      0.0000         0.0000         0.0000         0.0000 # BSFRF

## Emphasis Factors (Priors/Penalties: 13 values)  [Penalty_emphasis(1,13)]
 10000.0000 #-- 1: Penalty on log_fdev (male+combined; female) to ensure they sum to zero
     1.0000 #-- 2: Penalty on mean F by fleet to regularize the solution
     0.0000 #-- 3: Not used
     0.0000 #-- 4: Not used
     0.0000 #-- 5: Not used
     0.0000 #-- 6: Smoothness penalty on the recruitment devs
     0.0000 #-- 7: Penalty on the difference of the mean_sex_ratio from 0.5
     0.0000 #-- 8: Smoothness penalty on molting probability
     0.0000 #-- 9: Smoothness penalty on selectivity patterns with class-specific coefficients
     1.0000 #--10: Smoothness penalty on initial numbers at length
     0.0000 #--11: Penalty on annual F-devs for males by fleet
     0.0000 #--12: Penalty on annual F-devs for females by fleet
     0.0000 #--13: Penalty on deviation parameters
```

In the above, the text in square brackets `[...]` indicates the GMACS emphasis variable and it's dimensions. Other emphasis variables include those for fishery or survey cpue data (`cpue_emphasis`) and size composition data (`lf_emphasis`) and are defined elsewhere in the ctl file. `tag_emphasis` is a single value and provides the means to emphasize or de-emhasize the "raw" total likelihood from fits to any tagging-related growth data. `catch_emphasis` is a vector that specifies the emphasis to apply to each catch dataframe given in the data file (one for each dataframe, in the order the dataframes are listed in the data file). `Penalty_Fdevs` is a matrix with a row for each fleet and four columns. The first two ("Mean_M_fdevs" and "Mean_F_fdevs") specify the first level of emphasis (by individual fleet) to apply to the squared sum of the (male, female) fishing mortality deviations (i.e., the penalties on the deviations not summing to zero). Note that a second, overall level of (multiplicative) emphasis is specified in the first element of the `Penalty_emphasis` vector. The latter two columns of `Penalty_Fdevs` specify the first level of sex-specific emphases placed on the sum of the squared fishing mortality deviations by fleet. Additional overall levels of multiplicative emphasis are specified in elements 11 and 12 of the `Penalty_emphasis` vector. The `Penalty_emphasis` vector consists of 13  multiplicative emphases to various the likelihood penalties noted in the code section above (and already noted with respect to elements 1, 2, 11, and 12).

The following code is used to calculate the "raw" penalties to which the values in the `Penalty_emphasis` vector will be applied:

```
  // 1) Penalty on log_fdev (male+combined; female) to ensure they sum to zero
  for ( int k = 1; k <= nfleet; k++ )
   {
    dvariable s     = mean(log_fdev(k));
    nlogPenalty(1) += Penalty_fdevs(k,1)*s*s;
    if (nsex > 1)
     {
      dvariable r     = mean(log_fdov(k));
      nlogPenalty(1) += Penalty_fdevs(k,2)*r*r;
     }
   }
   if (verbose >= 3) cout<<"finished penalties on log_fdev"<<endl;

  // 2) Penalty on mean F to regularize the solution.
  int irow = 1;
  if ( last_phase() ) irow = 2;
  dvariable fbar;
  dvariable ln_fbar;
  for ( int k = 1; k <= nfleet; k++ )
   for ( int j = 1; j <= nseason; j++ )
    {
     fbar = mean( trans(ft(k,1))(j) );
     if ( init_fbar(k) > 0 && fbar != 0 )
      {
       ln_fbar = log(fbar);
       nlogPenalty(2) += dnorm(ln_fbar, log(init_fbar(k)), pen_fstd(irow,k));
      }
     if (nsex==2)
      {
       fbar = mean( trans(ft(k,2))(j) );
       if ( fbar != 0 )
        {
         ln_fbar = log(fbar);
         nlogPenalty(2) += dnorm(ln_fbar, log_init_fbar_foff(k), pen_fstd(irow,k));
        }
      } 
    }
   
   if (verbose >= 3) cout<<"finished penalties on mean F"<<endl;

  // 5-6) Penalties on recruitment devs.
  //if ( !last_phase() )
   {
    if ( active(rec_dev_est) ) nlogPenalty(6) = dnorm(first_difference(rec_dev), 1.0);
   }
   if (verbose >= 3) cout<<"finished penalties on rec_devs"<<endl;

  // 7) Smoothness penalty on the recruitment devs
  if (nsex > 1) {
    SumRecF = 0; SumRecM = 0;
    for ( int i = syr; i <= nyrRetro; i++ )
     { SumRecF += recruits(2)(i); SumRecM += recruits(1)(i); }
    nlogPenalty(7) = square(log(SumRecF) - log(SumRecM));
  }
  if (verbose >= 3) cout<<"finished penalties on sex-specific recruitment"<<endl;

  // 8) Smoothness penalty on molting probability
  for (int h=1;h<=nsex;h++)
   if (bUseCustomMoltProbability2(h)==FREE_PROB_MOLT)
    for (int igrow=1;igrow<=nMoltVaries(h);igrow++)
     nlogPenalty(8) += dnorm(first_difference(molt_probability_in(1,igrow)), 1.0);  
  if (verbose >= 3) cout<<"finished Smoothness penalty on molting probability"<<endl;
   
  // 9) Smoothness penalty on selectivity patterns with class-specific coefficients
  nlogPenalty(9) = selex_smooth_pen;
  if (verbose >= 3) cout<<"Finished smoothness penalty on free selectivity"<<endl;

  // 10) Smoothness penalty on initial numbers at length
  for ( int k = 1; k <= n_grp; k++ ) 
   nlogPenalty(10) += dnorm(first_difference(logN0(k)), 1.0); 
  if (verbose >= 3) cout<<"Finished smoothness penalty on initial Ns"<<endl;

  // 11) Penalty on annual F-devs for males by fleet
  for ( int k = 1; k <= nfleet; k++ )
   nlogPenalty(11) += Penalty_fdevs(k,3)*sum(square(log_fdev(k)));
  if (verbose >= 3) cout<<"Finished smoothness penalty on annual devs"<<endl;

  // 12) Penalty on annual F-devs for females by fleet
  if (nsex > 1)
   for ( int k = 1; k <= nfleet; k++ )
    nlogPenalty(12) += Penalty_fdevs(k,4)*sum(square(log_fdov(k)));
  if (verbose >= 3) cout<<"Finished penalties on sex-specific devs"<<endl;
 
  // 13) Penality on deviation parameters
  nlogPenalty(13) = 0;
```

The data likelihood, including emphasis factors, is the sum over model fits to catch data, cpue data, size compositions, ??, tagging-related growth data, and non-tagging-related growth data:
```
  w_nloglike  = sum(elem_prod(nloglike(1),catch_emphasis));//--total likelihood for fits to fishery catch data
  w_nloglike += sum(elem_prod(nloglike(2),cpue_emphasis)); //--total likelihood for fits to fishery and survey cpue data
  w_nloglike += sum(elem_prod(nloglike(3),lf_emphasis));   //--total likelihood for fits to size composition data
  w_nloglike += sum(nloglike(4));                          //--??
  w_nloglike += sum(nloglike(5))*tag_emphasis;             //--fits to tagging-related growth data
  w_nloglike += sum(nloglike(6));                          //--fits to non-tagging-related growth data
```

The total objective function to be minimized in the model optimization includes the above component, as well as the emphasis-weighted penalties and others such as priors on the values of estimated parameters:
```
  objfun =  w_nloglike;//--term from aobve
  objfun +=  sum(elem_prod(nlogPenalty,Penalty_emphasis));//--sum of penalties weighted by penalty emphasis factors
  objfun += sum(priorDensity);//--sum of prior densities on estimated parameter values
  objfun += TempSS;           //--??
  objfun += grwthPosFun;      //--likelihood factor to keep non-tagging-related growth (molt increment) predictions positive
```