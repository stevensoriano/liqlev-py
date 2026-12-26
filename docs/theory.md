# Theory

Equation and page numbers refer to NASA CR-109847. The model is in Section 4.3.1
(pp. 4-18 to 4-26) and the program listing in Appendix B (pp. B-5 to B-9).

## What the model describes

A tank holds saturated liquid. The vent removes vapor, the pressure falls and the
liquid flashes to stay saturated. A fraction of the vapor forms at the wall and
rises there as a layer of bubbles. The model replaces the bubbles with a
continuous vapor film of thickness delta(Z). The volume of that film lifts the
liquid level.

| Symbol | Listing | Column in `history` | Unit |
|---|---|---|---|
| P, pressure | `P2` | `pressure_psia` | psia |
| T, temperature | `T2` | `temperature_R` | R |
| liquid mass | `XML2` | `liquid_mass_lbm` | lbm |
| ullage vapor mass | `XMVAP2` | `ullage_mass_lbm` | lbm |
| h, liquid height | `H2` | `height_ft` | ft |
| (h - h0)/h0 | `HRATIO` | `level_rise` | |
| epsilon, wall fraction | `EPS` | `epsilon` | |
| beta, share of the evaporated mass in the film | `BETA` | `beta` | |
| V_BL, film volume | `VBL2` | `layer_volume_ft3` | ft^3 |
| delta at the surface | `DELBLZ` | `layer_thickness_ft` | ft |
| K1 | `AK1` | `k1` | ft^0.5/s |
| K2 | `AK2` | `k2` | 1/s |
| K3 | `AK3` | `k3` | ft^-0.5 |
| film vapor lost to the ullage in a step | `XMDTBL` | `layer_outflow_lbm` | lbm |
| ullage mass from the volume balance | `XMVAP3` | `ullage_mass_from_volume_lbm` | lbm |

## Equations

Depressurization (Eq. 4-45), with m_l and m_g the liquid and ullage vapor mass:

    dP/dt = -m_vent / [ m_l Cs (dT/dP)/hfg + m_g (1/P - (dT/dP)/T) ]

Wall fraction (Eq. 4-25), used when no epsilon schedule is given:

    epsilon = S_w / (S_w + A)

S_w is the wetted wall and A the liquid surface.

Bubble velocity (Eq. 4-19) with the film relation (Eq. 4-18) gives the film speed
u = (2/3) K1 delta^0.5, where

    K1 = 1.5 * 0.73 * [ (6/pi) (1+S_l)(1+S_v) g (rho_l - rho_v)/rho_l ]^0.5     (Eq. 4-30)
    K2 = -epsilon Cs rho_l (dT/dP)(dP/dt) / (rho_v hfg)                         (Eq. 4-31)

S_l and S_v are the spacings between bubbles in bubble diameters.

Film shape in a cylinder of diameter D (Eq. 4-33) and its series (Eq. 4-36):

    delta^0.5 d(delta) / (D/4 - delta) = K3 dZ
    K3 Z = 8 [ delta^1.5/(3D) + 4 delta^2.5/(5D^2) + 16 delta^3.5/(7D^3) + ... ]

Film volume (Eq. 4-38):

    K3 V_BL = 8 pi [ delta^2.5/5 + 4 delta^3.5/(7D) + 16 delta^4.5/(9D^2) + ... ]

Vapor balance on the film (Eq. 4-40). K3 is the value that satisfies it over the
step, which makes the film grow with time:

    dV_BL/dt = K2 m_l/rho_l - u delta pi D

## Order of one time step

Properties are taken at the temperature at the start of the step. Schedules are
evaluated at the middle of the step.

1. Compute dP/dt, then the new pressure, temperature and liquid mass.
2. Compute epsilon, K1 and K2.
3. Solve the film: find delta, V_BL and K3 at the new height so that the vapor
   balance closes.
4. Move the level by the change of film volume less the volume of liquid that
   evaporated.
5. Update the ullage vapor mass.
6. Stop at the final pressure, the end time, a full tank or a failed film
   solution.

## Film solution

The listing searches for K3 by factors of ten and then by interpolation, solves
for delta inside each trial, and stops the run after 80 trials. This package
solves the same equations in another way, so that every step reaches a tight
tolerance.

For the plain cylinder the unknown is delta^1.5. For a given delta the series
give K3 Z and K3 V_BL, so their ratio V_BL/Z does not contain K3. The new height is
linear in V_BL, so height, volume and K3 follow directly. The vapor balance is
then one equation in one unknown. It is solved by false position with the
Illinois weighting, between zero and delta = D/4.

For other shapes the unknown is K3, and the search doubles K3 until it has a
bracket. Both searches are limited to 100 trials and accept a step when the error
is below 1e-9 of the vapor that enters and leaves the film in that step.

## Tanks of other shapes

With area A(Z), perimeter P(Z) = 2 (pi A)^0.5 and q = (2/3) P delta^1.5, the film
equation becomes

    dq/dZ = K3 (A - P delta),   dV_BL/dZ = P delta

and reduces to Eq. 4-33 for a cylinder. It is integrated from the bottom to the
surface with fourth-order Runge-Kutta steps. The film is never thicker than A/P.
The surface height in the film integral is extrapolated from the previous step.
The new level comes from the tank's volume table.

This extension is not part of the report.

## Where the listing differs from the equations

`shape="cylinder"` follows the listing, because that reproduces the printed
results.

| Item | Equations | Listing |
|---|---|---|
| Constant inside K1 | (6/pi) x 32.174 = 61.45 with g in g's | 10.80 |
| Factor before K1 | 1.5 x 0.73 = 1.095 | 1.089 |
| Series for K3 Z, term n | divided by 2n + 1 | divided by 2^n + 1 |
| Series for K3 V_BL, term n | 4 pi 4^(n-1) / (n + 1.5) | pi (2n + 1) / (n + 1.5) |
| Area in the level update | area outside the film | whole section |
| Evaporated liquid in the level update | not in Eq. 4-42 | subtracted |

The first item matters most. 10.80 is close to (6/pi) x 32.174^0.5 = 10.83, which
suggests that the square root of standard gravity was entered where standard
gravity itself belongs. The report does not explain the number. The listing
K1 is 2.4 times smaller than Eq. 4-30, so the film is thicker and the level rises
more. Multiplying `gravity_g` by 5.75 gives the K1 of Eq. 4-30.

Other shapes use the K1 of the listing and the film equation itself, without the
series.

## Properties

For hydrogen the default is the set of curve fits printed in the listing (p. B-6).
Between 34 and 42 R they differ from CoolProp by these amounts:

| Property | Difference |
|---|---|
| Liquid density | -0.2 to -0.1 percent |
| Vapor density | +3.6 to +4.2 percent |
| Liquid heat capacity | -2.2 to -0.2 percent |
| Heat of vaporization | -3.0 to -0.4 percent |
| dP/dT | +2.2 to +2.7 percent |

Other fluids use CoolProp saturation tables. `property_model="coolprop"` selects
them for hydrogen too.
