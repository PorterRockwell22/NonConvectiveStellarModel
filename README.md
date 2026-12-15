# Non-Convective Stellar Model of the Sun
The is a RK4-shooting solver for the non-convective stellar structure ODE's, it works to produce a decent approximation for the sun's structure. It utilizes RK4 and shoots for the core values of pressure and temperature which are required for the initial boundary problem. Once it finds the correct values it uses RK4 a final time to give you the results. We cannot just use known solar values for the core pressure and temperature because convection in the real sun shifts them; therefore, they must be solved for first. 

The convection-less core temperature is ~94% accurate with the real core of the sun, and the rest of the model's values are in that range of accuracy:
P_c = 1.604e+16 Pa, T_c = 1.421e+07 K, rho_c = 8.33e+04 kg/m^3
R = 0.88 R_sun, M = 1.000 M_sun
L = 1.00 L_sun, T_surf = 3.82e+05 K
Making this a useful approximation of the stellar structure. The solved stellar values are given by:
<img width="1500" height="800" alt="Solarresults" src="https://github.com/user-attachments/assets/dcf975a1-344c-45c7-86b9-a51d62b3ed3e" />
The resulting mappings for the temperature and energy released via fusion is:
<img width="640" height="480" alt="temperturemap" src="https://github.com/user-attachments/assets/8ee9b188-eb3f-4172-b69e-4e807a5c9057" />
<img width="640" height="480" alt="energymap" src="https://github.com/user-attachments/assets/2ffb9947-b45b-4e66-be67-541e222501ed" />


