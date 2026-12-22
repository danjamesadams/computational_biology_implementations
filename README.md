[![tests](https://github.com/danjamesadams/python_farquhar/actions/workflows/tests.yml/badge.svg)](https://github.com/<user>/<repo>/actions/workflows/tests.yml)
[![coverage](https://danjamesadams.github.io/python_farquhar/coverage.svg)](https://danjamesadams.github.io/python_farquhar/)

# A Biochemical Model of Photosynthetic CO<sub>2</sub> Assimilation in Leaves of C<sub>3</sub> Species

An implementation of Farquhar, von Caemmerer & Berry (1980) in Python. This model explains the shape of the A–C<sub>i</sub> curve and all 42 (plus two appendix) equations in the paper are implemented and tested. I made use of [Pint](https://pint.readthedocs.io) to add unit checking to the tests, adding an extra level of robustness.
<br>
<br>

## Table of Contents

- [Notebooks](#notebooks)
- [Parameters](#parameters)
- [Further Development](#further-development)
- [References](#references)
<br>
<br>

## Notebooks
This repository project leans on the verification of my implementations through recreating the figures presented in the paper.
A notebook containing the code used, output figures and associated notes can be found [here](notebooks/paper_figures.ipynb). 
This is best viewed in dark mode (some of the figures explicitly use white lines) and so a [pre-formatted PDF copy](notebooks/paper_figures.pdf) (without the code lines) is also provided.
<br>
<br>

## Parameters

The table below is adapted from the paper's own table on pages 88–89 and lists every symbol with its units, a short description and the equations it appears in. I used it while implementing to keep units and meanings consistent. Note that:

- A lowercase symbol (e.g. $v_c$, $j$) is on a chlorophyll basis and a capital (e.g. $V_c$, $J$) is on a leaf-area basis.
- A symbol can be an input to one equation and an output of another - the table below just lists whether a symbol is involved in an equation. It could actually be a useful exercise for this type of thing to have a graph-based implementation where each node is a parameter.

| Symbol       | Units                                      | Description                                                                  | Equations                            |
|--------------|--------------------------------------------|------------------------------------------------------------------------------|--------------------------------------|
| $A$          | μmol m<sup>-2</sup> s<sup>-1</sup>         | Net rate of CO<sub>2</sub> assimilation                                      | 1, 37, 40-42                         |
| $V_c$        | μmol m<sup>-2</sup> s<sup>-1</sup>         | Rate of carboxylation                                                        | 1-2, 4-7, 11                         |
| $V_o$        | μmol m<sup>-2</sup> s<sup>-1</sup>         | Rate of oxygenation                                                          | 1, 3-6                               |
| $R_d$        | μmol m<sup>-2</sup> s<sup>-1</sup>         | Rate of 'dark respiration'                                                   | 1, 39-40                             |
| $V_{c_\max}$ | μmol m<sup>-2</sup> s<sup>-1</sup>         | Maximum velocity of carboxylase activity                                     | 2, 4, 9, 16, 39-42                   |
| $C$          | μbar                                       | Partial pressure of CO<sub>2</sub>                                           | 2-4, 9, 13, 17, 42                   |
| $K_c$        | μbar                                       | Michaelis-Menten constant for CO<sub>2</sub>                                 | 2-4, 9, 13, 17, 38-42                |
| $O$          | mbar                                       | Partial pressure of O<sub>2</sub>                                            | 2-4, 9, 13, 17, 38-42                |
| $K_o$        | mbar                                       | Michaelis-Menten constant for O<sub>2</sub>                                  | 2-4, 9, 13, 17, 38-42                |
| $R$          | μM*                                        | Concentration of free (unbound) RuBP                                         | 2-3                                  |
| $K'_r$       | μM*                                        | Effective Michaelis-Menten constant for RuBP                                 | 2-3                                  |
| $V_{o_\max}$ | μmol m<sup>-2</sup> s<sup>-1</sup>         | Maximum velocity of oxygenase activity                                       | 3-4, 16                              |
| $\phi$       | None                                       | Ratio (number) of oxygenations that occur per carboxylation                  | 4, 6-7, 10, 17, 18, 22-24, 27-29, 37 |
| $J$          | μEq m<sup>-2</sup> s<sup>-1</sup>          | Potential rate of electron transport (on area basis)                         | 8, 10                                |
| $f$          | None                                       | Fraction of light not absorbed by chloroplast lamellae                       | 8, 37                                |              
| $I$          | μmol photons m<sup>-2</sup> s<sup>-1</sup> | Irradiance (absorbed photon flux)                                            | 8, 37                                |
| $W_c$        | μmol m<sup>-2</sup> s<sup>-1</sup>         | Rate of carboxylation (limited by RuBP saturation)                           | 9, 11                                |
| $J'$         | μEq m<sup>-2</sup> s<sup>-1</sup>          | Electron transport limit on carboxylation rate, given $\phi$ (on area basis) | 10-11                                |
| $v_c$        | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Rate of carboxylation at enzyme concentrations found *in vivo*               | 12, 14, 18, 22-24, 30, 34            |
| $k'_c$       | s<sup>-1</sup>                             | Scaled<sup>†</sup> turnover number of the carboxylase site                   | 12-14, 31, 34                        |
| $R_t$        | μmol g Chl<sup>-1</sup>                    | Total concentration (free **and** bound) of RuBP                             | 12, 14, 19, 26-27                    |
| $k_c$        | s<sup>-1</sup>                             | Turnover number of the carboxylase site                                      | 13, 15-17, 38                        |
| $E_t$        | μmol g Chl<sup>-1</sup>                    | Total concentration of enzyme sites                                          | 14-15, 32-34                         |
| $v_{c_\max}$ | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Maximum carboxylation rate at saturating CO<sub>2</sub> levels               | 15                                   |
| $k_o$        | s<sup>-1</sup>                             | Turnover number of the oxygenase site                                        | 16-17, 38                            |
| $v_o$        | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Rate of oxygenation at enzyme concentrations found *in vivo*                 | 17-18                                |
| $R_p$        | μmol g Chl<sup>-1</sup>                    | Pool size of potential acceptors (linked to phosphoglycerate)                | 19, 25-27, 31                        |
| $N_t$        | μmol g Chl<sup>-1</sup>                    | Total concentration of NADPH and NADP<sup>+</sup>                            | 20-21, 23, 26                        |
| $j$          | μEq g Chl<sup>-1</sup> s<sup>-1</sup>      | Potential rate of electron transport                                         | 21, 23, 27                           |
| $m$          | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Maximum rate of reduction of phosphoglycerate                                | 26-27, 29                            |
| $j'$         | μEq g Chl<sup>-1</sup> s<sup>-1</sup>      | Electron transport limit on carboxylation rate, given $\phi$                 | 27-28, 30, 32-34                     |
| $m'$         | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Phosphoglycerate reduction limit on carboxylation rate, given $\phi$         | 27, 29-30, 32-33                     |
| $p$          | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Carboxylation rate limit on pool size of acceptors, given $\phi$             | 30-33                                |
| $T$          | K                                          | Temperature (in Kelvin)                                                      | 35-36                                |
| $E$          | J mol<sup>-1</sup>                         | Activation energy                                                            | 35-36                                |
| $R_u$        | J K<sup>-1</sup> mol<sup>-1</sup>          | Universal gas constant (denoted in paper as <u>R</u>)                        | 35-36                                |
| $j_{max}$    | μEq g Chl<sup>-1</sup> s<sup>-1</sup>      | Light-saturated potential rate of electron transport                         | 36                                   |
| $S$          | J K<sup>-1</sup> mol<sup>-1</sup>          | Thermodynamic constant<sup>‡</sup>                                           | 36                                   |
| $H$          | J mol<sup>-1</sup>                         | Thermodynamic constant<sup>‡</sup>                                           | 36                                   |
| $Γ_*$        | μbar                                       | CO<sub>2</sub> compensation point without dark respiration                   | 38-42                                |
| $Γ$          | μbar                                       | CO<sub>2</sub> compensation point                                            | 39                                   |       
| $J_{max}$    | μEq m<sup>-2</sup> s<sup>-1</sup>          | Light-saturated potential rate of electron transport (on area basis)         | A1-A2                                |
| $ρ$          | g m<sup>-2</sup>                           | Superficial density of chlorophyll                                           | Not directly used<sup>§</sup>        |
| $Z$          | μEq m<sup>-2</sup> s<sup>-1</sup>          | Curvature parameter                                                          | A2                                   |

\* Neither units nor 'standard values' are provided for RuBisCo kinetics ($R$, $K'_r$) in the paper; these units are taken from *von Caemmerer S (2000)*.<br>
<sup>†</sup> $k'_c$ is the fixed turnover number of the enzyme ($k_c$) adjusted by the CO<sub>2</sub>/O<sub>2</sub> competitive inhibition term used in equations 2 and 9.  
<sup>‡</sup> Values in paper taken from *Nolan and Smillie (1976)*.<br>
<sup>§</sup> Though $ρ$ is not directly used in any equation, it is used whenever converting between chlorophyll and leaf.
<br>
<br>

## Further Development
Below is a list of improvements and future work that could be implemented to improve the repo.
* **Implementation of the remaining appendix equations**: currently only A2 and A3 are coded up due to their use in recreating figures. 

* **Implementation of variant equations**: Some equations have alternate algebraic equivalents carried in the paper text but not numbered as specific equations (e.g. Equation 1 on p84). These are often used in the figure recreations and would be good to have coded up and tested, rather than just appearing in the figure recreation like at present.

* **Use of sympy or other equation library**: allowing every equation to be rearranged to return different values given different inputs would make this far more usable.

* **Removal or rework of [*AssimilationLimitsLeaf* and *AssimilationLimitsChloroplast* dataclasses](farquhar/parameters.py)**: I thought these two helper classes would be useful early on in development; they did save me constantly typing out the same variables but they also require many instantiations where some variables go unused.

* **Implementation of Michaelis-Menten equation for competitive inhibition element**: the paper makes frequent use of the Michaelis-Menten model (shown below with carboxylation example) for modelling enzyme kinetics. This is a highly repeated code segment that could be easily swapped out for a helper function to improve readability.
```math
\begin{aligned}
V_0 &= \frac{V_{max}[S]}{K^{app}_{m} + [S]} && \text{where} && K^{app}_{m} = K_m(1 + \frac{[I]}{K_I}) \\[1em]
V_c &= V_{c_{max}} \cdot \frac{C}{C + K_c(1 + O/K_o)} && \text{e.g.}
\end{aligned}
```

* **Extension to C<sub>4</sub> plants**: something like von Caammerer (2021) would be a good place to start with this!
<br>
<br>

## References
[1] Farquhar, GD, von Caemmerer, S, Berry, JA (1980). A biochemical model of photosynthetic CO2 assimilation in leaves of C<sub>3</sub> species. *Planta*, **149**(1): 78–90<br>
[2] von Caemmerer, S (2000). *Biochemical Models of Leaf Photosynthesis.* Techniques in Plant Sciences, no. 2. Collingwood, Victoria: CSIRO Publishing. ISBN: 9780643103405<br>
[3] Nolan WG, Smillie RM (1976). Multi-temperature effects on Hill reaction activity of barley chloroplasts. *Biochim Biophys Acta*, **440**(3): 461-475
