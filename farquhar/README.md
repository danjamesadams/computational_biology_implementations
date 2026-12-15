# A Biochemical Model of Photosynthetic CO<sub>2</sub> Assimilation in Leaves of C<sub>3</sub> Species

An implementation of Farquhar, von Caemmerer & Berry (1980) in Python. This model explains the shape of the A–C<sub>i</sub> curve and all 42 equations in the paper are implemented and tested. I made use of [Pint](https://pint.readthedocs.io) to add unit checking to the tests, adding an extra level of robustness.

## Table of Contents

- [My Approach](#My-Approach)
- [Notebooks](#Notebooks)
- [Parameters](#Parameters)
  - [Notes](#Notes)
- [References](#References)

## My Approach

**Faithful transcription first.**<br>Each numbered equation is its own function whose arguments and output use the paper's symbols and units, so any line of code can be traced back to the page. Equations are grouped to follow the paper's three sections: limitations to the rate of assimilation, integrating the rate-limiting processes at the chloroplast level, and extension from the chloroplast to the leaf.

**Units as a correctness check.**<br>Every quantity carries units, and I treated unit errors as bugs to understand rather than annoyances to suppress. This caught several real problems. Stoichiometric coefficients (such as the 4 in 4 + 4φ) turned out to carry units of their own, and the paper's µmol of photons and µEq of electrons are separate dimensions linked by the Stark–Einstein relationship, which I encoded as an explicit Pint context so the conversion is visible and tested.

**Tests as validation.**<br>I wrote tests alongside each equation and checked them against values in the paper's tables, plus limits and relationships that follow from the maths (e.g. eq 37 against a finite-difference slope of the assimilation pipeline, and eq 35 against the paper's Q<sub>10</sub> values). Coverage is 100% by line and branch, but coverage shows which code ran, so the checks above are the more important evidence.

**Documented judgment calls.**<br>Where the paper was silent or ambiguous, I recorded the decision rather than hiding it:
- R and K′<sub>r</sub> have no values or units in the paper. K′<sub>r</sub> is taken from von Caemmerer (2000) and R is an explicitly chosen placeholder.
- Eq 23 only describes an asymptotic relationship and has no worked numerical example, so it is tested through its limits.
- Eq 36's temperature response only reproduces the paper's own value (467 at 25 °C) once eq 35's Arrhenius term is used. [Add one line on how you found this.]

## Notebooks

The notebooks use the implemented model rather than re-deriving it. Each addresses one question:

# PART ABOUT HOW Z WAS SO FUCKY BUT WE HAVE REASONABLE EVIDENCE FOR TREATING IT HOW WE HAVE:
* a fit to the printed curves, the fixed-Z version failing at cold temperatures, and the paper's own framing of Z and K′r as analogous curvature parameters (which, written dimensionlessly, are Z/J_max and K′r/E_t). I'd still call it an inference and not something the paper states.
^ the above is espesh for Figs 4 and 5 (and mayvbe 11, check)

1. **A–C<sub>i</sub> curves** [`notebooks/...`]: reproduces the classic response and shows where Rubisco and RuBP-regeneration limitation bind.
2. **Light response** [`notebooks/...`]: assimilation against irradiance and the quantum-yield slope (eq 37).
3. **Temperature and model failure** [`notebooks/...`]: extends the model beyond the physiological range to show what it does not capture, such as thermal inactivation of Rubisco.

## Parameters

The table below is adapted from the paper's own table on pages 88–89 and lists every symbol with its units, a short description, and the equations it appears in. I used it while implementing to keep units and meanings consistent. Note that:

- A lowercase symbol (e.g. *v*<sub>c</sub>, *j*) is on a chlorophyll basis, and a capital (e.g. *V*<sub>c</sub>, *J*) is on a leaf-area basis.
- A symbol can be an input to one equation and an output of another, so the table does not say which is which. [Link the equation-level input/output table here.]
- Symbols marked "Unused" do not appear directly in any equation but define identities or limits that scope other equations.
- 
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
| $J_{max}$    | μEq m<sup>-2</sup> s<sup>-1</sup>          | Light-saturated potential rate of electron transport (on area basis)      | A1-A2                                |
| $ρ$          | g m<sup>-2</sup>                           | Superficial density of chlorophyll                                        | Not directly used<sup>§</sup>        |
| $Z$          | μEq m<sup>-2</sup> s<sup>-1</sup>          | Curvature parameter                                                       | A2                                   |

### Notes
\* Neither units nor 'standard values' are provided for RuBisCo kinetics ($R$, $K'_r$) in the paper; these units are taken from *von Caemmerer S (2000)*.<br>
<sup>†</sup> $k'_c$ is the fixed turnover number of the enzyme ($k_c$) adjusted by the CO<sub>2</sub>/O<sub>2</sub> competitive inhibition term used in equations 2 and 9.  
<sup>‡</sup> Values in paper taken from *Nolan and Smillie (1976)*.<br>
<sup>§</sup> Though $ρ$ is not directly used in any equation, it is used whenever converting between chlorophyll and leaf.

## References
[1] Farquhar, GD, von Caemmerer, S, Berry, JA (1980). A biochemical model of photosynthetic CO2 assimilation in leaves of C3 species. *Planta*, **149**(1): 78–90<br>
[2] von Caemmerer, S (2000). *Biochemical Models of Leaf Photosynthesis.* Techniques in Plant Sciences, no. 2. Collingwood, Victoria: CSIRO Publishing. ISBN: 9780643103405<br>
[3] Nolan WG, Smillie RM (1976). Multi-temperature effects on Hill reaction activity of barley chloroplasts. *Biochim Biophys Acta*, **440**(3): 461-475
