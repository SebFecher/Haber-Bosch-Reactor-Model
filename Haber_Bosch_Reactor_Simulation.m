% ======================================================================================
% Haber–Bosch Three-Stage Packed Bed Reactor Model
% Assumptions:
% 1. Non-isothermal
% 2. Isobaric
% 3. All inerts present in the fresh feed are negligible 
% 4. 50% ammonia slip in phase separator
% 5. 1% removal of recycle content via the purge
% 6. The volume of the 3 beds are split by 20/30/50% of the total volume
%
% Notes:
% The modified Temkin kinetics model and fugacity coefficents are by Dyson & Simon (1968)
% Equation for equilibrium constant, Kp, by Gillespie and Beattie (1930)
% Ergun's equation used to calculate the pressure drop
% =======================================================================================

function Haber_Bosch_Reactor_Simulation()

 % ================
 % Constants
 % ================

    % Initial Operating Conditions
    T0 = 653.15;     % K
    P = 80;    % bar

    % Fresh feed flowrate (kmol/h)
    F_fresh_total_base = 0.01891;

    % Composition of fresh feed (3:1 molar ratio)
    yH2_f = 0.7478;
    yN2_f = 0.2493;
    yAr_f = 0.002981;

    % Flowrates of fresh feed (kmol/h)
    F_fresh = [yN2_f, yH2_f, 0, yAr_f] * F_fresh_total_base;
    
    % 1% of NH3 in reactor outlet remains in gas leaving the phase separator
    NH3_slip = 0.5;

    % 1% of separator gas is purged
    beta_purge = 0.01;

    % Kinetic parameters for catalyst A301
    k0 = 0.874e16;          
    Ea = 187996.3;      
    alpha = 0.5;   

    % Ideal Gas Law (J/(kmol))
    R_ideal_gas = 8.314;

    % Numerical floor to for ammonia's fugacity coefficient to prevent a division by zero
    aNH3_floor = 1e-10;

    %Reactor bed length to diameter ratio
    LD_ratio = 5;

    % Catalyst bed void fraction
    VF = 0.4;
    % Bulk density of A301 catalyst (kg/m^3)
    rho_bulk = 3250;

    % Heat capacity of Argon
    Cp_Ar = 20.786;

    % Hyperparameter: catalyst bed volume (m^3) to integrate over
    V_cat = 0.003;
    % Catalyst beds share of the total volume
    V1 = 0.2 * V_cat;
    V2 = 0.3 * V_cat;
    V3 = 0.5 * V_cat;

 % =========
 % Sizing
 % =========

    % Calculating the volume of reactor (m^3)
    V_reactor = V_cat / (1 - VF);
    % Calculating the diameter and length of the reactor (m)
    D = (4*V_reactor/(LD_ratio*pi))^(1/3);
    L = LD_ratio * D;

    % Calculating catalyst weight (kg)
    W_cat = rho_bulk * V_cat;
    % Calculating cross-section area (m^2)
    A = pi*(D^2/4);

 % ======================================================================
 % Setting up a thermodynamic model to account for change in temperature
 % ======================================================================

    % Shomate Cp coefficients (Nist)
    A_N2=28.98641;  B_N2= 1.85397;   C_N2=-9.647459;  D_N2=16.63537;  E_N2=0.000117;
    A_H2=33.066178; B_H2=-11.363417; C_H2=11.432816;  D_H2=-2.772874; E_H2=-0.158558;
    A_NH3=19.99563; B_NH3=49.77119;  C_NH3=-15.37599; D_NH3= 1.921168; E_NH3=0.189174;

    % Reference temperature (K)
    Tref = 298.15; 
    % Enthalpy change for forward reaction at Tref (kJ/kmol)
    dH_ref = -92400;
    
    Tgrid = linspace(350, 900, 2000);
    tgrid = Tgrid/1000;

    CpN2_grid  = A_N2  + B_N2.*tgrid  + C_N2.*tgrid.^2  + D_N2.*tgrid.^3  + E_N2./(tgrid.^2);
    CpH2_grid  = A_H2  + B_H2.*tgrid  + C_H2.*tgrid.^2  + D_H2.*tgrid.^3  + E_H2./(tgrid.^2);
    CpNH3_grid = A_NH3 + B_NH3.*tgrid + C_NH3.*tgrid.^2 + D_NH3.*tgrid.^3 + E_NH3./(tgrid.^2);

    dCp_grid = 2*CpNH3_grid - CpN2_grid - 3*CpH2_grid;
    I_from_350 = cumtrapz(Tgrid, dCp_grid);                   
    I_at_Tref  = interp1(Tgrid, I_from_350, Tref, 'pchip');    
    I_from_Tref = I_from_350 - I_at_Tref;                      
    dH_rxn_grid = dH_ref + I_from_Tref;       


 % ============================================================
 % Recycle content for Vbed integration
 % ============================================================

 function recycle = recycle_content(R_guess)
        R_guess = R_guess(:);

    Fi_guess = F_fresh(:) + R_guess;

    outg = run_3beds(Fi_guess, T0);
    Fo_guess = outg.Fo;

    Gg = [Fo_guess(1); Fo_guess(2); NH3_slip*Fo_guess(3); Fo_guess(4)];
     
    R_new = (1-beta_purge) * Gg;

    recycle = R_new - R_guess;

 end

 % ============================================================
 % Recycle content for Vbed integration - For variable reactor inlet
 % temperature graph
 % ============================================================
function recycle = recycle_content_T(R_guess, Tin)
    R_guess = R_guess(:);

    % Mixer
    Fi_guess = F_fresh(:) + R_guess;

    outg = run_3beds(Fi_guess, Tin);
    Fo_guess = outg.Fo;

    Gg = [Fo_guess(1); Fo_guess(2); NH3_slip*Fo_guess(3); Fo_guess(4)];
    R_new = (1-beta_purge) * Gg;

    recycle = R_new - R_guess;
end

 % ============================================================
 % Solving ODEs by integration over Vbed 
 % ============================================================

    % Running the ODE solver over Vbed
 function sol = run_bed(Fi, T0, V)
    y0 = [Fi(:); T0];
   
    % Setting numerical accuracy for the MatLab solve - ode45 
    opts = odeset('RelTol',1e-10,'AbsTol',1e-10);
    sol = ode45(@PFR_ode, [0, V], y0, opts);

 end 

 function out = run_3beds(Fin, T0)

    % Bed 1
    sol1 = run_bed(Fin, T0, V1);
    y1 = sol1.y(:,end);
    F1 = y1(1:4);   
    T1 = y1(5);

    % Flowrates leaving bed 1
    out.F1 = F1;
    % Temperature leaving Bed 1
    out.T1 = T1;

    % Intercooler 1 - reset temperature to T0
    F1c = F1;            
    T1c = T0;

    % Bed 2
    sol2 = run_bed(F1c, T1c, V2);
    y2 = sol2.y(:,end);
    F2 = y2(1:4);   
    T2 = y2(5);

    % Flowrates leaving bed 2
    out.F2 = F2;
    % Temperature leaving bed 2
    out.T2 = T2;

    % Intercooler 2 - reset temperature to T0
    F2c = F2;
    T2c = T0;

    % Bed 3
    sol3 = run_bed(F2c, T2c, V3);
    y3 = sol3.y(:,end);
    % Reactor outlets
    out.Fo = y3(1:4);
    out.To = y3(5);

    % For plotting (continuous V axis)
    out.V = [sol1.x, V1 + sol2.x, V1+V2 + sol3.x];
    out.Y = [sol1.y, sol2.y, sol3.y];

 end
 
 function dydV = PFR_ode(~, y)
   
    % Flowrates of N2, H2, NH3 in kmol/h
    FN2 = y(1);
    FH2 = y(2);
    FNH3 = y(3);
    FAr = y(4);

    T_local = y(5);   % Local temperature (K)

    F_total = FN2 + FH2 + FNH3 + FAr;

    % Mole fractions
    yN2 = FN2 / F_total;
    yH2 = FH2 / F_total;
    yNH3 = FNH3 / F_total;

    % Fugacity coefficient equations
    phiN2 = 0.93431737 + 0.3101804e-3*T_local + 0.295896e-3*P - 0.2707279e-6*T_local^2 + 0.4775207e-6*P^2;

    phiH2 = exp((exp(-3.84027*T_local^1.25 + 0.541))*P - (exp(-0.1263*T_local^0.5 - 15.980))*P^2 + 300*(exp(-0.0119017*T_local - 5.941))*(exp(-P/300)-1));

    phiNH3 = 0.1438996 + 0.2028538e-2*T_local - 0.448762e-3*P - 0.1142945e-5*T_local^2 + 0.2761216e-6*P^2;

    % Fugacities (bar)
    fN2  = phiN2  * yN2  * P;
    fH2  = phiH2  * yH2  * P;
    fNH3 = phiNH3 * yNH3 * P;

    % Activities when standard state = 1 bar
    aN2  = fN2;
    aH2  = fH2;
    aNH3 = max(fNH3, aNH3_floor);

    % Kp correlation
    log10Kp = -2.691122*log10(T_local) - 5.519265e-5*T_local + 1.848863e-7*T_local^2 + 2001.6/T_local + 2.6899;
    Kp = 10^(log10Kp);

    % k2: Reverse reaction rate (kmol/m^3/h)
    k2 = k0 * exp(-Ea/(R_ideal_gas*T_local));

    % Modified Temkin euation to calculate ammonia formation rate (kmol/m^3/h)
    rNH3 = 2*k2*((Kp^2 * aN2 * ( (aH2^3)/(aNH3^2) )^alpha) - (( (aNH3^2)/(aH2^3) )^(1-alpha)));

    % PFR mole balances in terms of Vbed
    dN2_dV  = -0.5 * rNH3;
    dH2_dV  = -1.5 * rNH3;
    dNH3_dV = rNH3;
    dAr_dV = 0;  %Inert therefore no change
    
    % r_extent (kmol/m^3/h)
    r_extent = rNH3/2;

    % Cp(T) at local T (Shomate)
    T_shomate = T_local/1000;
    Cp_N2  = A_N2  + B_N2*T_shomate  + C_N2*T_shomate^2  + D_N2*T_shomate^3  + E_N2/(T_shomate^2);
    Cp_H2  = A_H2  + B_H2*T_shomate  + C_H2*T_shomate^2  + D_H2*T_shomate^3  + E_H2/(T_shomate^2);
    Cp_NH3 = A_NH3 + B_NH3*T_shomate + C_NH3*T_shomate^2 + D_NH3*T_shomate^3 + E_NH3/(T_shomate^2);

    Cp_mix = FN2*Cp_N2 + FH2*Cp_H2 + FNH3*Cp_NH3 + FAr*Cp_Ar; % kJ/h/K

    % ΔH_rxn(T) from precomputed grid
    dH_rxn_T = interp1(Tgrid, dH_rxn_grid, T_local, 'pchip', 'extrap');

    dT_dV = -(dH_rxn_T * r_extent) / Cp_mix;

    dydV = [dN2_dV; dH2_dV; dNH3_dV; dAr_dV; dT_dV];

 end


 % =========================
 % Solving the mass balance
 % =========================

    % Initial guess (kmol/h)
    x0 = [1; 3; 0.1; 4];    

    % Ensuring recyle flows to be positive
    z0 = sqrt(max(x0, 0));

    opts = optimoptions('fsolve','Display','iter', 'FunctionTolerance',1e-10,'StepTolerance',1e-10);

    z_sol = fsolve(@(z) recycle_content(z.^2), z0, opts);

    % Converged recycle
    R = z_sol(:).^2;
    F_in = F_fresh(:) + R;

    % Run final reactor with converged inlet
    out = run_3beds(F_in, T0);
    
    % Flowrates leaving bed 1
    F1_out = out.F1(:);
    % Flowrates leaving bed 2
    F2_out = out.F2(:);

    % Flowrates at reactor outlet (kmol/h)
    F_out = out.Fo;

    % Separator gas
    G = [F_out(1); F_out(2); NH3_slip*F_out(3); F_out(4)];

    % Purge and recycle flowrates (kmol/h)
    Pu = beta_purge * G;
    R_check = (1-beta_purge) * G;
    % Condensed NH3 product
    NH3_product = F_out(3) - G(3);

    % Single-pass conversion (based on reactor inlet)
    Xsp = ((F_in(1) - F_out(1)) / F_in(1)) * 100;

    % Overall conversion
    X_overall = (1 - Pu(1) / F_fresh(1)) * 100;

 % ================================================
 % Calculating temperature change over the reactor
 % ================================================
    % Temperature at outlet (K)
    T_out = out.To;

    % Temperature rise (K)
    deltaT = T_out - T0;

 % ==========
 %  Results
 % ==========

    fprintf('\n=== RESULTS (Non-Isothermal/Non-Isobaric/3-Beds) ===\n');
    fprintf('Reactor inlet (kmol/h): N2=%.4g, H2=%.4g, NH3=%.4g, Ar=%.4g\n', F_in);
    fprintf('Bed 1 outlet (kmol/h): N2=%.4g, H2=%.4g, NH3=%.4g, Ar=%.4g\n', F1_out);
    fprintf('Bed 2 outlet (kmol/h): N2=%.4g, H2=%.4g, NH3=%.4g, Ar=%.4g\n', F2_out);
    fprintf('Reactor outlet (kmol/h): N2=%.4g, H2=%.4g, NH3=%.4g, Ar=%.4g\n', F_out);
    fprintf('Separator gas (kmol/h): N2=%.4g, H2=%.4g, NH3=%.4g, Ar=%.4g\n', G);
    fprintf('Purge (kmol/h): N2=%.4g, H2=%.4g, NH3=%.4g, Ar=%.4g\n', Pu);
    fprintf('Recycle (kmol/h): N2=%.4g, H2=%.4g, NH3=%.4g, Ar=%.4g\n', R_check);
    fprintf('NH3 product (kmol/h):  %.4g\n', NH3_product);
    fprintf('Single-pass conversion: %.4g\n', Xsp);
    fprintf('Overall conversion: %.4g\n', X_overall);
    fprintf('Temperature leaving Bed 1 (K): %.4g\n', out.T1);
    fprintf('Temperature leaving Bed 2 (K): %.4g\n', out.T2);
    fprintf('Outlet temperature (K): %.4g\n', T_out);
    fprintf('Temperature rise ΔT (K): %.4g\n', deltaT);
    fprintf('Bed diameter D (m): %.4g\n', D);
    fprintf('Bed length L (m): %.4g\n', L);
    fprintf('Catalyst weight (kg): %.4g\n', W_cat);   


 % =========
 % Plots
 % =========

 % =================================================================
 % Single-pass conversion vs Temperature for the multi-stage reactor
 % =================================================================

   Yprof = out.Y;

   FN2_prof = Yprof(1,:);
   T_prof_C = Yprof(5,:) - 273.15;

   Xsp_prof = ((F_in(1) - FN2_prof) ./ F_in(1)) * 100;

   figure(1);
   plot(T_prof_C, Xsp_prof, 'LineWidth', 1.5);
   xlabel('Temperature (°C)');
   ylabel('Single-pass conversion (%)');
   title('Single-pass conversion against temperature');
   grid on; xlim([370 440]);


% ========================================================================================
% Temperature and Single-Pass Conversion vs Catalyst Bed Volume for Varying Feed Flowrates
% ========================================================================================

    flow_factors = [0.8, 1.0, 1.2];
    labels = {'-20%','Base','+20%'};

    % Create and clear figure 3
    fig3 = figure(3);
    clf(fig3);
    hold on;

    % Create and clear figure 4
    fig4 = figure(4);
    clf(fig4);
    hold on;

for i = 1:length(flow_factors)

    % Adjust fresh feed flowrate
    F_fresh_total = F_fresh_total_base * flow_factors(i);

    % Recalculate fresh feed component flowrates
    F_fresh = [yN2_f, yH2_f, 0, yAr_f] * F_fresh_total;

    % Initial guess for recycle
    x0 = [1; 3; 0.1; 4];
    z0 = sqrt(max(x0, 0));

    % Solve recycle loop
    z_sol = fsolve(@(z) recycle_content(z.^2), z0, opts);
    R = z_sol(:).^2;

    % Total reactor inlet
    F_in = F_fresh(:) + R;

    % Run reactor
    out = run_3beds(F_in, T0);

    % Profiles
    Vprof = out.V;
    Tprof_C = out.Y(5,:) - 273.15;
    FN2_prof = out.Y(1,:);
    Xsp_prof = ((F_in(1) - FN2_prof) ./ F_in(1)) * 100;

    % Plot temperature
    figure(fig3);
    plot(Vprof, Tprof_C, 'LineWidth', 1.5, 'DisplayName', labels{i});

    % Plot conversion
    figure(fig4);
    plot(Vprof, Xsp_prof, 'LineWidth', 1.5, 'DisplayName', labels{i});

end

    figure(fig3);
    xlabel('Catalyst bed volume, V (m^3)');
    ylabel('Temperature (°C)');
    title('Temperature profile along catalyst bed volume');
    legend('Location','best');
    grid on;
    hold off;

    figure(fig4);
    xlabel('Catalyst bed volume, V (m^3)');
    ylabel('Single-pass conversion (%)');
    title('Single-pass conversion along catalyst bed volume');
    legend('Location','best');
    grid on;
    hold off;

 % =========================================================================
 % Ammonia Formation Rate vs Reactor Volume for Different Inlet Temperatures
 % =========================================================================


Tin_values = [T0+50, T0, T0-50];   % K
titles = {'T_0 + 50 K', 'T_0', 'T_0 - 50 K'};
colours = {
    [0.8500 0.3250 0.0980] % red
    [0 0.4470 0.7410]      % blue
    [0.4660 0.6740 0.1880] % green
                         };

figure;

 for i = 1:length(Tin_values)

    Tin = Tin_values(i);

    % Reset fresh feed to base case
    F_fresh = [yN2_f, yH2_f, 0, yAr_f] * F_fresh_total_base;

    % Initial guess for recycle
    x0 = [1; 3; 0.1; 4];
    z0 = sqrt(max(x0, 0));

    % Solve recycle loop for this inlet temperature
    z_sol = fsolve(@(z) recycle_content_T(z.^2, Tin), z0, opts);
    R = z_sol(:).^2;

    % Reactor inlet
    F_in = F_fresh(:) + R;

    % Run reactor
    out = run_3beds(F_in, Tin);

    % Profiles
    Yprof = out.Y;
    Vprof = out.V;

    FN2  = Yprof(1,:);
    FH2  = Yprof(2,:);
    FNH3 = Yprof(3,:);
    FAr  = Yprof(4,:);
    Tloc = Yprof(5,:);

    Ftot = FN2 + FH2 + FNH3 + FAr;

    yN2  = FN2  ./ Ftot;
    yH2  = FH2  ./ Ftot;
    yNH3 = FNH3 ./ Ftot;

    % Fugacity coefficients
    phiN2 = 0.93431737 + 0.3101804e-3.*Tloc + 0.295896e-3.*P ...
          - 0.2707279e-6.*Tloc.^2 + 0.4775207e-6.*P.^2;

    phiH2 = exp((exp(-3.84027.*Tloc.^1.25 + 0.541)).*P ...
          - (exp(-0.1263.*Tloc.^0.5 - 15.980)).*P.^2 ...
          + 300*(exp(-0.0119017.*Tloc - 5.941)).*(exp(-P./300)-1));

    phiNH3 = 0.1438996 + 0.2028538e-2.*Tloc - 0.448762e-3.*P ...
           - 0.1142945e-5.*Tloc.^2 + 0.2761216e-6.*P.^2;

    % Fugacities / activities
    fN2  = phiN2  .* yN2  .* P;
    fH2  = phiH2  .* yH2  .* P;
    fNH3 = phiNH3 .* yNH3 .* P;

    aN2  = fN2;
    aH2  = fH2;
    aNH3 = max(fNH3, aNH3_floor);

    % Equilibrium constant
    log10Kp = -2.691122.*log10(Tloc) - 5.519265e-5.*Tloc ...
            + 1.848863e-7.*Tloc.^2 + 2001.6./Tloc + 2.6899;
    Kp = 10.^log10Kp;

    % Rate constant
    k2 = k0 .* exp(-Ea ./ (R_ideal_gas.*Tloc));

    % Ammonia formation rate
    rNH3_prof = 2.*k2 .* ( (Kp.^2 .* aN2 .* ((aH2.^3)./(aNH3.^2)).^alpha) ...
               - (((aNH3.^2)./(aH2.^3)).^(1-alpha)) );

    % Subplot
    subplot(3,1,i)
    plot(Vprof, rNH3_prof, 'Color', colours{i}, 'LineWidth', 1.5);
    grid on;
    xline(V1, '--k');
    xline(V1+V2, '--k');

    xlabel('Catalyst bed volume, V (m^3)');
    ylabel('r_{NH_3} (kmol m^{-3} h^{-1})');
    title(titles{i});

 end


end