# Outcome-Misclassification-for-Preterm-Birth-Analysis

A bayesian hierachical model for preterm birth outcome misclassification.

This project was presented at the 2023 Conference on Statistical Practice in San Francisco, CA.


## Model Specification

### Bayesian Hierarchical Model for Outcome misclassification

Let <i>Z<sub>i</sub></i> denote the true unobserved binary PTB status for pregnancy <i>i</i>. The probability of PTB (<i>p<sub>i</sub></i>) is modeled via logistic regression:

<p align="center"><img src="https://latex.codecogs.com/svg.image?Z_i%20%5Csim%20%5Ctext%7BBern%7D%28p_i%29%20%5Cqquad%20%5Clog%5Cleft%28%5Cfrac%7Bp_i%7D%7B1-p_i%7D%5Cright%29%20%3D%20%5Cboldsymbol%7BX%7D_i%27%5Cboldsymbol%7B%5Cbeta%7D" /></p>

where <b><i>X</i></b><sub><i>i</i></sub>′ is the vector of covariates, and <b><i>β</i></b> is the corresponding coefficient vector. We observe two error-prone binary outcomes, <i>Y</i><sub>1<i>i</i></sub> and <i>Y</i><sub>2<i>i</i></sub>, that correspond to the PTB status based on the LMP and CE estimation. Given the sensitivities and specificities of the two PTB estimates, <i>Y</i><sub>1<i>i</i></sub> and <i>Y</i><sub>2<i>i</i></sub> follow the following Bernoulli distributions

<p align="center"><img src="https://latex.codecogs.com/svg.image?Y_%7B1i%7D%20%5Cmid%20Z_i%20%5Csim%20%5Ctext%7BBern%7D%5Cleft%28Z_i%20%5Ctimes%20p_%7B1%2Csen%7D%20%2B%20%281%20-%20Z_i%29%20%5Ctimes%20%281%20-%20p_%7B1%2Cspec%7D%29%5Cright%29" /></p>

<p align="center"><img src="https://latex.codecogs.com/svg.image?Y_%7B2i%7D%20%5Cmid%20Z_i%20%5Csim%20%5Ctext%7BBern%7D%5Cleft%28Z_i%20%5Ctimes%20p_%7B2%2Csen%7D%20%2B%20%281%20-%20Z_i%29%20%5Ctimes%20%281%20-%20p_%7B2%2Cspec%7D%29%5Cright%29" /></p>

<i>Y</i><sub>1<i>i</i></sub> and <i>Y</i><sub>2<i>i</i></sub> are assumed to be conditionally independent given <i>Y<sub>i</sub></i>.

The sensitivity and specificity parameters are also modelled on the logistic scale. For the sensitivity parameter for the LMP estimate, we have

<p align="center"><img src="https://latex.codecogs.com/svg.image?%5Clog%5Cleft%28%5Cfrac%7Bp_%7B1%2Csen%7D%7D%7B1-p_%7B1%2Csen%7D%7D%5Cright%29%20%3D%20%5Cboldsymbol%7BZ%7D_i%27%5Cboldsymbol%7B%5Calpha%7D_%7B1%2Csens%7D." /></p>

Finally, regression parameters <b><i>β</i></b>, <b><i>α</i></b><sub>1,sens</sub>, <b><i>α</i></b><sub>2,sens</sub>, <b><i>α</i></b><sub>1,spec</sub> and <b><i>α</i></b><sub>2,spec</sub> are given noninformative Normal priors.
