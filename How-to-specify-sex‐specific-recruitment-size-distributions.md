The size distribution for recruitment in GMACS is a gamma distribution, characterized by a shape parameter (`ra`) and a scale parameter (`rbeta`), where the mean of the untruncated distribution is $ra * rbeta$. These parameters are specified in the GMACS ctl file as part of the "theta" vector. An example of specifying the theta parameters is shown here (everything following a `#` is a comment):

```
## ———————————————————————————————————————————————————————————————————————————————————— ##
## RECRUITMENT                                                                          ##																					
## ival     lb        ub    phz  prior  p1      p2         # parameter                  ##																					
## ———————————————————————————————————————————————————————————————————————————————————— ##																					
    8.0    -10       20     -2    0   -10.0    20.0     # logR0																					
    8.0    -10       20     -1    0    10.0    20.0     # logRini, to estimate if NOT initialized at unfished (n68)																					
    8.0    -10       20      1    0    10.0    20.0     # logRbar, to estimate if NOT initialized at unfished 																					
   35.2     10       42.5   -4    0    32.5     2.25    # ra: recruitment size distribution expected value (males or combined)																					
    3.9     0.1      10.0   -4    0     0.1     5.0     # rbeta: recruitment size distribution scale (males or combined)																				
    0.0    -1         1     -4    0     0.0     1.0     # ra for females: ln-scale offset to ra for males												
    0.0    -1         1     -4    0     0.0     1.0     # rbeta for females: ln-scale offset to rbeta for males																				
  -0.69   -10         0.75  -4    0   -10.0     0.75    # ln(sigma_R)																					
    0.75    0.2       1.00  -2    3     3.0     2.00    # steepness																					
    0.0    -1         1     -3    3     1.01    1.01    # recruitment autocorrelation	
```

The initial values (`ival`), limits (`lb` and `ub`), and other parameter information are given for males (or single sex, or combined-sex models) on lines 4 and 5 above. In a two-sex model, the next two lines specify the ln-scale offset to the corresponding male parameter to obtain the female value. Thus, the actual shape value used for females in a two-sex model ($ra_{f_{actual}}$, say) would be 

$$ra_{f_{actual}} = ra_m \cdot exp(ra_f)$$

In a single-sex or combined-sex model, the values for specified for females are ignored. In the example above, the actual values for `ra` and `rbeta` will be the same as those for males because the ln-scale offsets are 0 *and* the offsets are not estimated (the estimation phases `phz` are < 0).