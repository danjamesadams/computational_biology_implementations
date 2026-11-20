# A Biochemical Model of Photosynthetic CO<sub>2</sub> Assimilation in Leaves of C<sub>3</sub> Species

Potentially some explanation of things here? This table will help me implement the equations by ensuring I use the 
correct units and understand what each term means!

Below is a table of each symbol (value, parameter), its units and a short explanation. The table has been adapted from 
the one provided on pages 88-89 is ordered according to which equations feature the symbol.

| Symbol       | Units                                      | Description                                                               | Equations                            |
|--------------|--------------------------------------------|---------------------------------------------------------------------------|--------------------------------------|
| $A$          | μmol m<sup>-2</sup> s<sup>-1</sup>         | Net rate of CO<sub>2</sub> assimilation                                   | 1, 37, 40-42                         |
| $V_c$        | μmol m<sup>-2</sup> s<sup>-1</sup>         | Rate of carboxylation                                                     | 1-2, 4-7, 11                         |
| $V_o$        | μmol m<sup>-2</sup> s<sup>-1</sup>         | Rate of oxygenation                                                       | 1, 3-6                               |
| $R_d$        | μmol m<sup>-2</sup> s<sup>-1</sup>         | Rate of 'dark respiration'                                                | 1, 39-40                             |
| $V_{c_\max}$ | μmol m<sup>-2</sup> s<sup>-1</sup>         | Maximum velocity of carboxylase activity                                  | 2, 4, 9, 16, 39-42                   |
| $C$          | μbar                                       | Partial pressure of CO<sub>2</sub>                                        | 2-4, 9, 13, 17, 42                   |
| $K_c$        | μbar                                       | Michaelis-Menten constant for CO<sub>2</sub>                              | 2-4, 9, 13, 17, 38-42                |
| $O$          | mbar                                       | Partial pressure of O<sub>2</sub>                                         | 2-4, 9, 13, 17, 38-42                |
| $K_o$        | mbar                                       | Michaelis-Menten constant for O<sub>2</sub>                               | 2-4, 9, 13, 17, 38-42                |
| $R$          | μM*                                        | Concentration of free (unbound) RuBP                                      | 2-3                                  |
| $K'_r$       | μM*                                        | Effective Michaelis-Menten constant for RuBP                              | 2-3                                  |
| $V_{o_\max}$ | μmol m<sup>-2</sup> s<sup>-1</sup>         | Maximum velocity of oxygenase activity                                    | 3-4, 16                              |
| $φ$          | None                                       | Ratio (number) of oxygenations that occur per carboxylation               | 4, 6-7, 10, 17, 18, 22-24, 27-29, 37 |
| $J$          | μEq m<sup>-2</sup> s<sup>-1</sup>          | Potential rate of electron transport (on area basis)                      | 8, 10                                |
| $f$          | None                                       | Fraction of light not absorbed by chloroplast lamellae                    | 8, 37                                |              
| $I$          | μmol photons m<sup>-2</sup> s<sup>-1</sup> | Irradiance (absorbed photon flux)                                         | 8, 37                                |
| $W_c$        | μmol m<sup>-2</sup> s<sup>-1</sup>         | Rate of carboxylation (limited by RuBP saturation)                        | 9, 11                                |
| $J'$         | μEq m<sup>-2</sup> s<sup>-1</sup>          | Electron transport limit on carboxylation rate, given $φ$ (on area basis) | 10-11                                |
| $v_c$        | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Rate of carboxylation at enzyme concentrations found *in vivo*            | 12, 14, 17-18, 22-24, 30, 34         |
| $k'_c$       | s<sup>-1</sup>                             | Scaled<sup>†</sup> turnover number of the carboxylase site                | 12-14, 31, 34                        |
| $R_t$        | μmol g Chl<sup>-1</sup>                    | Total concentration (free **and** bound) of RuBP                          | 12, 14, 19, 26-27                    |
| $k_c$        | s<sup>-1</sup>                             | Turnover number of the carboxylase site                                   | 13, 15-17, 38                        |
| $E_t$        | μmol g Chl<sup>-1</sup>                    | Total concentration of enzyme sites                                       | 14-15, 32-34                         |
| $v_{c_\max}$ | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Maximum carboxylation rate at saturating CO<sub>2</sub> levels            | 15                                   |
| $k_o$        | s<sup>-1</sup>                             | Turnover number of the oxygenase site                                     | 16-17, 38                            |
| $v_o$        | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Rate of oxygenation at enzyme concentrations found *in vivo*              | 17-18                                |
| $R_p$        | μmol g Chl<sup>-1</sup>                    | Pool size of potential acceptors (linked to phosphoglycerate)             | 19, 25-27, 31                        |
| $N_t$        | μmol g Chl<sup>-1</sup>                    | Total concentration of NADPH and NADP<sup>+</sup>                         | 20-21, 23, 26                        |
| $j$          | μEq g Chl<sup>-1</sup> s<sup>-1</sup>      | Potential rate of electron transport                                      | 21, 23, 27                           |
| $m$          | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Maximum rate of reduction of phosphoglycerate                             | 26-27, 29                            |
| $j'$         | μEq g Chl<sup>-1</sup> s<sup>-1</sup>      | Electron transport limit on carboxylation rate, given $φ$                 | 27-28, 30, 32-34                     |
| $m'$         | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Phosphoglycerate reduction limit on carboxylation rate, given $φ$         | 27, 29-30, 32-33                     |
| $p$          | μmol g Chl<sup>-1</sup> s<sup>-1</sup>     | Carboxylation rate limit on pool size of acceptors, given $φ$             | 30-33                                |
| $T$          | K                                          | Temperature (in Kelvin)                                                   | 35-36                                |
| $E$          | J mol<sup>-1</sup>                         | Activation energy                                                         | 35-36                                |
| $R_u$        | J K<sup>-1</sup> mol<sup>-1</sup>          | Universal gas constant (denoted in paper as <u>R</u>)                     | 35-36                                |
| $j_{max}$    | μEq g Chl<sup>-1</sup> s<sup>-1</sup>      | Light-saturated potential rate of electron transport                      | 36                                   |
| $S$          | J K<sup>-1</sup> mol<sup>-1</sup>          | Thermodynamic constant<sup>‡</sup>                                        | 36                                   |
| $H$          | J mol<sup>-1</sup>                         | Thermodynamic constant<sup>‡</sup>                                        | 36                                   |
| $Γ_*$        | μbar                                       | CO<sub>2</sub> compensation point without dark respiration                | 38-42                                |
| $Γ$          | μbar                                       | CO<sub>2</sub> compensation point                                         | 39                                   |       
| $J_{max}$    | μEq m<sup>-2</sup> s<sup>-1</sup>          | Light-saturated potential rate of electron transport (on area basis)      | Unused<sup>§</sup>                   |
| $ρ$          | g m<sup>-2</sup>                           | Superficial density of chlorophyll                                        | Unused<sup>§</sup>                   |

\* Neither units nor 'standard values' are provided for RuBisCo kinetics ($R$, $K'_r$) in the paper; these units are taken from *von Caemmerer S (2000)*.<br>
<sup>†</sup> $k'_c$ is the fixed turnover number of the enzyme ($k_c$) adjusted by the CO<sub>2</sub>/O<sub>2</sub> competitive inhibition term used in equations 2 and 9.  
<sup>‡</sup> Values in paper taken from *Nolan and Smillie (1976)*.<br>
<sup>§</sup> These values were not directly used in any of the equations presented, but rather were part of either identities or limits that scope other equations.
That is not to stay that these are not important! Rho specifically is the bridge between the chlorophyll and leaf bases. 

<h2>References</h2>
[1] Farquhar, GD, von Caemmerer, S, Berry, JA (1980). A biochemical model of photosynthetic CO2 assimilation in leaves of C3 species. *Planta*, **149**(1): 78–90<br>
[2] von Caemmerer, S (2000). *Biochemical Models of Leaf Photosynthesis.* Techniques in Plant Sciences, no. 2. Collingwood, Victoria: CSIRO Publishing. ISBN: 9780643103405<br>
[3] Nolan WG, Smillie RM (1976). Multi-temperature effects on Hill reaction activity of barley chloroplasts. *Biochim Biophys Acta*, **440**(3): 461-475
