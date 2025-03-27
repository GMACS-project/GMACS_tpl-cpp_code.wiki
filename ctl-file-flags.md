### Prior types
  * 0: Uniform   - parameters are the range of the uniform prior
  * 1: Normal    - parameters are the mean and sd
  * 2: Lognormal - parameters are the mean and sd of the log
  * 3: Beta      - parameters are the two beta parameters [see dbeta]
  * 4: Gamma     - parameters are the two gamma parameters [see dgamma]

### Growth transition types
#### Options for the growth matrix
  * 1: Pre-specified growth transition matrix (requires molt probability)
  * 2: Pre-specified size transition matrix (molt probability is ignored)
  * 3: Growth increment is gamma distributed (requires molt probability)
  * 4: Post-molt size is gamma distributed (requires molt probability)
  * 5: Von Bert.: kappa varies among individuals (requires molt probability)
  * 6: Von Bert.: Linf varies among individuals (requires molt probability)
  * 7: Von Bert.: kappa and Linf varies among individuals (requires molt probability)
  * 8: Growth increment is normally distributed (requires molt probability)

#### Options for the growth increment model matrix
  * 1: Linear 
    - intercept
    - slope
    - ln-scale gamma distribution scale parameter
  * 2: Individual
  * 3: Individual (Same as 2)
  * 4: Power law for mean post-molt size 
    - ln-scale intercept
    - ln-scale slope
    - ln-scale gamma distribution scale parameter
  * 5: Alternative power law for mean post-molt size. 
    - reference (small) pre-molt size (constant: must have phase < 0)
    - mean post-molt size at small reference pre-molt size
    - reference (large) pre-molt size (constant: must have phase < 0)
    - mean post-molt size at large reference pre-molt size
    - ln-scale gamma distribution scale parameter


##### Options for the molt probability function
  * 0: Pre-specified
  * 1: Constant at 1
  * 2: Logistic
  * 3: Individual

##### Options for the mature probability function
  * 0: Pre-specified
  * 1: Constant at 1
  * 2: Logistic
  * 3: Individual

