clear; clc;

%% === FIXED PARAMETERS ===
L = 1.5; 
Nx = 300;
x = linspace(0, L, Nx); 
dx = x(2) - x(1);
x_norm = x / L;

% Temperatures
T0    = 300;                 % K
T_SS0 = 1250 + 273.15;       % K

% Mass flow rates
mP0  = 20 / 3600;            % kg/s (tyre)
mSS0 = 5 * mP0;              % kg/s (steel)
mG0  = 3.6 / 3600;           % kg/s (N2)

% Properties
cpP   = 1500; 
cp_SS = 468; 
cpG   = 1040;
sigma = 5.670e-8;
EPS   = 0.85;
k_eff = 30;                  % effective contact conductance multiplier [W/m^2-K]
Dh_pyro = 647e3;             % J/kg
yVG   = 0.69;

A       = 8.7e10;            % 1/s
E       = 159e3;             % J/mol
R       = 8.314;             % J/mol-K
n_react = 3.08;

VF_rad = 0.4;                

% Convection (gas to bed / gas to steel via same h)
k_g = 0.04; 
d_p = 0.004; 
Nu  = 5;
h   = Nu * k_g / d_p;        % W/m^2-K

% Kiln parameters (for vP & residence time)
inclination_deg = 0.5;  rpm = 1.2;  D_kiln = 0.4;
inclination_rad = deg2rad(inclination_deg);
omega = 2 * pi * rpm / 60;
k_slip = 0.4;
vP = k_slip * D_kiln * omega * sin(inclination_rad);
res_time = L / vP;           % s

%% === PARTICLE & CONTACT AREA ===
d_SS = 0.008; 
rho_SS = 7800;
V_particle = (pi/6) * d_SS^3;
N_per_m = (mSS0 / vP) / (rho_SS * V_particle);      % # spheres per meter of kiln
A_particle = pi * (d_SS/2)^2;                        % m^2 (projected)
fill_factor = 0.03;                                  % fraction in effective contact
A_contact_base = N_per_m * A_particle * fill_factor; % m^2 per axial meter

%% === INITIALIZATION ===
TP   = zeros(1, Nx);  TP(1)   = T0;          % tyre [K]
T_SS = zeros(1, Nx);  T_SS(1) = T_SS0;       % steel [K]
TG   = zeros(1, Nx);  TG(1)   = T0;          % gas [K]
C    = zeros(1, Nx);                       % conversion [-]
mP   = zeros(1, Nx);  mP(1)   = mP0;         % kg/s (axial control volume basis)

% Heat terms (W/m)
q_cond_all   = zeros(1, Nx);
q_rad_all    = zeros(1, Nx);
q_conv_all   = zeros(1, Nx);
q_total_all  = zeros(1, Nx);

% Cumulative integrals (rectangle rule, consistent with your previous approach)
Q_total_power = zeros(1, Nx);   % [W]   cumulative heat duty
Q_spec        = zeros(1, Nx);   % [J/kg] cumulative specific energy to bed

%% === MAIN LOOP ===
for i = 2:Nx
    A_contact_local = A_contact_base;

    % --- Kinetics ---
    rate = (yVG * mP(i-1)) * A * exp(-E / (R * TP(i-1))) * (1 - C(i-1))^n_react;  % kg/s per m

 
    q_cond = k_eff * (T_SS(i-1) - TP(i-1)) * A_contact_local;                     % W/m
    q_rad  = VF_rad * EPS * sigma * (T_SS(i-1)^4 - TP(i-1)^4) * A_contact_local; % W/m
    q_conv = h * A_contact_local * (TG(i-1) - TP(i-1));                           % W/m
    q_total = max(0, q_cond + q_rad + q_conv);                                    % W/m

    % --- Gas heating ---
    dTGdx = (h * A_contact_local * (T_SS(i-1) - TG(i-1))) / (mG0 * cpG);         % K/m

    % --- Loggers ---
    q_cond_all(i)   = q_cond;
    q_rad_all(i)    = q_rad;
    q_conv_all(i)   = q_conv;
    q_total_all(i)  = q_total;

    % --- Cumulative (rectangle rule to match your prior method) ---
    Q_total_power(i) = Q_total_power(i-1) + q_total * dx;          % (W/m)*m = W
    Q_spec(i)        = Q_spec(i-1)        + (q_total/mP0) * dx;    % [(W/m)/(kg/s)]*m = J/kg

    % --- Mass & energy balances ---
    dmdx  = -rate;
    mP(i) = mP(i-1) + dmdx * dx;

    dTPdx = (q_total - rate * Dh_pyro) / (mP(i) * cpP);
    TP(i) = min(T_SS(i-1), TP(i-1) + dTPdx * dx);

    dTSSdx  = - (q_cond + q_rad + q_conv) / (mSS0 * cp_SS);
    T_SS(i) = T_SS(i-1) + dTSSdx * dx;

    TG(i) = TG(i-1) + dTGdx * dx;

    dCdx  = rate / (yVG * mP0);
    C(i)  = min(1, C(i-1) + dCdx * dx);
end

%% === PLOTTING: Temperatures / Conversion / Cumulative Specific Energy ===
TP_C  = TP  - 273.15;
TSS_C = T_SS- 273.15;
TG_C  = TG  - 273.15;

% Axial Temperature Profile
figure('Position',[100,100,1000,260]);
plot(x_norm, TP_C,  'r-','LineWidth',2); hold on;      % Bed = red
plot(x_norm, TG_C,  'b--','LineWidth',2);              % Gas = blue dashed
plot(x_norm, TSS_C, 'k:','LineWidth',2);               % Susceptors = black dotted
xlabel('x / L'); ylabel('Temperature [°C]');
legend('Bed','Gas','Susceptors','Location','SouthEast');
title('Axial Temperature Profile (Induction Model)'); grid on; xlim([0,1]);

% Conversion
figure('Position',[100,380,1000,260]);
plot(x_norm, C*100, 'k-','LineWidth',2);
xlabel('x / L'); ylabel('Conversion [%]');
title('Pyrolysis Conversion Profile (Induction Model)'); grid on; xlim([0,1]); ylim([0,105]);

% Cumulative Specific Energy
figure('Position',[100,660,1000,260]);
plot(x_norm, Q_spec/1000, 'm-','LineWidth',2);   
xlabel('x / L'); ylabel('Cumulative Specific Energy [kJ/kg]');
title('Cumulative Specific Energy to Bed (Induction Model)'); grid on; xlim([0,1]);

%% === PLOTTING: Heat-Mode Decomposition ===
col_cond = [1 0 0];        % red
col_conv = [0 0 1];        % blue
col_rad  = [0 0.6 0];      % green-ish

% 1) Conduction only
figure('Position',[100,100,1000,240]);
plot(x_norm, q_cond_all/1000, '-','Color',col_cond,'LineWidth',2);
xlabel('x / L'); ylabel('Conduction [kW/m]');
title('Axial Conduction Heat Transfer (Induction Model)'); grid on; xlim([0,1]);

% 2) Convection only
figure('Position',[100,360,1000,240]);
plot(x_norm, q_conv_all/1000, '-','Color',col_conv,'LineWidth',2);
xlabel('x / L'); ylabel('Convection [kW/m]');
title('Axial Convection Heat Transfer (Induction Model)'); grid on; xlim([0,1]);

% 3) Radiation only
figure('Position',[100,620,1000,240]);
plot(x_norm, q_rad_all/1000,  '-','Color',col_rad,'LineWidth',2);
xlabel('x / L'); ylabel('Radiation [kW/m]');
title('Axial Radiation Heat Transfer (Induction Model)'); grid on; xlim([0,1]);

% 4) Combined overlay
figure('Position',[100,880,1000,260]);
plot(x_norm, q_cond_all/1000, '-','Color',col_cond,'LineWidth',2); hold on;
plot(x_norm, q_conv_all/1000, '-','Color',col_conv,'LineWidth',2);
plot(x_norm, q_rad_all/1000,  '-','Color',col_rad,'LineWidth',2);
xlabel('x / L'); ylabel('Heat Transfer [kW/m]');
legend('Conduction','Convection','Radiation','Location','NorthEast');
title('Conduction, Convection, and Radiation Along Kiln (Induction Model)'); 
grid on; xlim([0,1]);


%% === SUMMARY  ===
fprintf('\n-- CONTINUOUS HEATING PYROLYSIS MODEL ---\n');
fprintf('Inclination Angle       = %.2f deg\n', inclination_deg);
fprintf('Rotation Speed          = %.2f rpm\n', rpm);
fprintf('Bed Axial Velocity      = %.4f m/s\n', vP);
fprintf('Total Residence Time    = %.1f min\n', res_time/60);
fprintf('Final Tyre Temperature  = %.1f °C\n', TP(end) - 273.15);
fprintf('Final Conversion        = %.1f %%\n', C(end) * 100);
fprintf('Final Stainless Steel T = %.1f °C\n', T_SS(end) - 273.15);
fprintf('Cumulative Heat Duty    = %.2f kW\n', Q_total_power(end) / 1000);
fprintf('Specific Energy to Bed  = %.0f kJ/kg (Δh_pyro = 647 kJ/kg)\n', Q_spec(end) / 1000);
fprintf('Effective A_contact     = %.4f m²/m\n', A_contact_base);
