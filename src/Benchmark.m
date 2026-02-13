clear; clc;

%% === FIXED PARAMETERS ===
D      = 0.38;          % kiln diameter [m]
L      = 1.5;           % kiln length [m]
n_rpm  = 1.2;           % rotation speed [rpm]
n      = n_rpm / 60;    % rotation speed [Hz]
H_deg  = 32;            % dynamic angle of repose [deg]
H_rad  = deg2rad(H_deg);
beta   = deg2rad(0.5);  % kiln inclination [rad]
R      = D / 2;
dP1    = 1e-3;          % min particle diameter [m]
dP0    = 4e-3;          % max particle diameter [m]

% Thermal and physical
T_wall = 650 + 273.15;  % wall temperature [K]
T0     = 300;           % inlet temperature [K]
rhoB   = 463;           % bulk bed density [kg/m^3]
rhoP   = 1100;          % polymer density [kg/m^3]
kP     = 0.38;          % polymer thermal conductivity [W/m-K]
cpP    = 1500;          % polymer heat capacity [J/kg-K]
cpG    = 1000;          % gas heat capacity [J/kg-K]
A      = 8.7e10;        % Arrhenius pre-exponential
E      = 159e3;         % activation energy [J/mol]
n_react= 3.08;          % reaction order
Rgas   = 8.314;         % gas constant [J/mol-K]
yVG    = 0.65;          % volatile yield (gas fraction)
Dh_pyro= 647e3;         % pyrolysis enthalpy [J/kg of volatiles]
EPS_w  = 0.9;           % wall emissivity
EPS_p  = 0.85;          % bed emissivity
sigma  = 5.670374419e-8;% Stefan–Boltzmann [W/m^2-K^4]

% Mass flow rates
mP0 = 20 / 3600;        % solid mass flow [kg/s]
mG0 = 0.1 * mP0;        % gas mass flow [kg/s]

% Axial grid
Nx     = 300;
x      = linspace(0, L, Nx);
dx     = x(2) - x(1);
x_norm = x / L;

% Initial profiles
mP        = zeros(1, Nx); mP(1) = mP0;
TP        = zeros(1, Nx); TP(1) = T0;
C         = zeros(1, Nx);
TG        = zeros(1, Nx); TG(1) = T0;
q_wall_vec= zeros(1, Nx);

% Per-mode heat-transfer logs (W/m); positive into bed
q_cond_all = zeros(1, Nx);   % conduction
q_conv_all = zeros(1, Nx);   % convection wall -> bed
q_rad_all  = zeros(1, Nx);   % radiation wall -> bed

%% === GEOMETRY PRE-CALCULATION ===
F = zeros(1, Nx);     % fill fraction [-]
H = zeros(1, Nx);     % bed height [m]

H_outlet_dam = 0.10 * D;
F_end        = 0.1;
phi_end      = acos(1 - F_end * 2 * pi / (2 * sin(2 * acos(1 - F_end * 2 * pi))));
H_end        = R * (1 - cos(phi_end));
H(Nx)        = max(H_end, H_outlet_dam);

% Backward integration of H(x)
for i = Nx:-1:2
    Bd    = 0.75 * mP(i) * tan(H_rad) / (pi * n * rhoB * R^3);
    B     = tan(beta) / cos(H_rad);
    denom = (1 - (1 - H(i)/R)^2)^1.5;
    dHdx  = -Bd * B / denom;
    H(i-1)= H(i) - dHdx * dx;
end

% Fill fraction from bed height
for i = 1:Nx
    phi  = acos(1 - H(i)/R);
    F(i) = (phi - sin(phi)*cos(phi)) / pi;
end

A_cov = pi * R^2 .* F;               % covered cross-section [m^2]
L_cov = R .* (2 * acos(1 - H/R));    % bed contact perimeter per axial length [m/m]

%% === MAIN SIMULATION LOOP ===
heat_start          = floor(0.10 * Nx);  % heated zone start index
heat_end            = ceil(0.90 * Nx);   % heated zone end index
res_time_integral   = 0;

res_time_vec = zeros(1, Nx);
Fr_vec       = zeros(1, Nx);
Fr_crit_vec  = zeros(1, Nx);
Bi_vec       = zeros(1, Nx);

% Particle shrinkage model (axial)
dP_vec = dP0 * exp(-2 * x_norm) + dP1 * (1 - exp(-2 * x_norm));

for i = 2:Nx
    % Axial stepping
    vP  = mP(i-1) / (rhoB * A_cov(i-1)); % superficial bed velocity [m/s]
    dt  = dx / vP;
    res_time_integral = res_time_integral + dt;
    res_time_vec(i)   = min(res_time_integral / 60, 26);  % cap at 26 min

    % Reaction rate (only in heated zone)
    if i >= heat_start && i <= heat_end
        rate = (yVG * mP0 / vP) * A * exp(-E / (Rgas * TP(i-1))) * (1 - C(i-1))^n_react; % [kg/m-s] equiv
    else
        rate = 0;
    end

    % Solid mass balance
    dmdx  = -rate;
    mP(i) = mP(i-1) + dmdx * dx * 0.9;

    % Wall-to-bed heat transfer (radiation + convection) in heated zone
    if i >= heat_start && i <= heat_end
        EPS_eff = (EPS_w * EPS_p) / (1/EPS_w + 1/EPS_p - 1);
        q_rad   = EPS_eff * sigma * (T_wall^4 - TP(i-1)^4) * L_cov(i-1);  % [W/m]
        q_conv  = 50 * (T_wall - TP(i-1)) * L_cov(i-1);                   % [W/m]
    else
        q_rad = 0; q_conv = 0;
    end

    % Store per-mode heat transfer
    q_rad_all(i)  = q_rad;
    q_conv_all(i) = q_conv;
    % q_cond_all(i) remains 0

    % Bed energy balance
    q_total   = q_rad + q_conv;            % [W/m]
    q_wall_vec(i) = q_total;
    dTPdx     = (q_total - rate * Dh_pyro / yVG) / (mP(i) * cpP);
    TP(i)     = TP(i-1) + dTPdx * dx;

    % Conversion
    C(i)      = (mP0 - mP(i)) / (yVG * mP0);
    C(i)      = min(C(i), 1);

    % Gas energy balance (gas-bed exchange)
    h_gb  = 30;                            % gas-bed heat transfer coefficient [W/m^2-K]
    A_int = L_cov(i-1);                    % contact perimeter [m per axial length]
    q_gb  = h_gb * A_int * (TP(i-1) - TG(i-1));  % [W/m]
    dTGdx = q_gb / (mG0 * cpG);                 % [K/m]
    TG(i) = TG(i-1) + dTGdx * dx;

    % Update geometry with progression
    phi  = acos(1 - H(i)/R);
    F(i) = (phi - sin(phi)*cos(phi)) / pi * (1 - 0.5 * C(i));

    A_cov(i) = pi * R^2 * F(i);
    L_cov(i) = R * (2 * acos(1 - H(i)/R));

    % Dimensionless groups
    Fr_vec(i)      = (2 * pi * n)^2 * H(i) / 9.81;
    Fr_crit_vec(i) = 8 * dP_vec(i) / D * (1 / sin(H_rad)^2) * (0.35 * H_rad - 8.75 * pi / 180)^2 * sin(H_rad);
    Bi_vec(i)      = 50 * dP_vec(i) / kP;
end


x_norm = x / L;
TP_C   = TP - 273.15;
TG_C   = TG - 273.15;

% Integrations
Q_total_power = cumtrapz(x, q_wall_vec);      % [W]  cumulative heat duty
Q_spec        = cumtrapz(x, q_wall_vec/mP0);  % [J/kg] cumulative specific energy

%% === PLOTTING ===
% Temperatures
figure('Position',[100,100,1000,250]);
plot(x_norm, TP_C, 'r-', 'LineWidth', 2); hold on;
plot(x_norm, TG_C, 'b--', 'LineWidth', 2);
xlabel('x / L'); ylabel('Temperature [°C]');
legend('Bed', 'Gas', 'Location', 'SouthEast'); legend boxoff;
title('Axial Temperature Profile'); grid on; xlim([0,1]);

% Conversion
figure('Position',[100,100,1000,250]);
plot(x_norm, C * 100, 'k-', 'LineWidth', 2);
xlabel('x / L'); ylabel('Conversion [%]');
title('Pyrolysis Conversion Profile'); grid on; xlim([0,1]); ylim([0,105]);

% Cumulative specific energy
figure('Position',[100,100,1000,250]);
plot(x_norm, Q_spec/1000, 'm-', 'LineWidth', 2);
xlabel('x / L'); ylabel('Cumulative Specific Energy [kJ/kg]');
title('Cumulative Specific Energy to Bed'); grid on; xlim([0,1]);

% Conduction (placeholder for completeness)
figure('Position',[100,100,1000,250]);
plot(x_norm, q_cond_all/1000, 'r-', 'LineWidth', 2);
xlabel('x / L'); ylabel('Conduction [kW/m]');
title('Axial Conduction Heat Transfer'); grid on; xlim([0,1]);

% Convection
figure('Position',[100,100,1000,250]);
plot(x_norm, q_conv_all/1000, 'b-', 'LineWidth', 2);
xlabel('x / L'); ylabel('Convection [kW/m]');
title('Axial Convection Heat Transfer'); grid on; xlim([0,1]);

% Radiation
figure('Position',[100,100,1000,250]);
plot(x_norm, q_rad_all/1000, 'g-', 'LineWidth', 2);
xlabel('x / L'); ylabel('Radiation [kW/m]');
title('Axial Radiation Heat Transfer'); grid on; xlim([0,1]);

% Combined comparison
figure('Position',[100,100,1000,250]);
plot(x_norm, q_cond_all/1000, 'r-', 'LineWidth', 2); hold on;
plot(x_norm, q_conv_all/1000, 'b-', 'LineWidth', 2);
plot(x_norm, q_rad_all/1000,  'g-', 'LineWidth', 2);
xlabel('x / L'); ylabel('Heat Transfer [kW/m]');
title('Conduction, Convection, and Radiation Along Kiln');
legend('Conduction','Convection','Radiation','Location','best'); legend boxoff;
grid on; xlim([0,1]);

%% === PRINT RESULTS ===
F_pct   = F * 100;
TP_end  = TP(end) - 273.15;
res_time= res_time_vec(end);
F1      = F_pct(1);
Fr_end  = Fr_vec(end);
Fr_crit_end = Fr_crit_vec(end);
Bi_end  = Bi_vec(end);

fprintf('\n=== Section 5.2 Constraint Summary ===\n');
fprintf('Bed Temp at Exit    = %.1f degC    (Target >= 640)\n', TP_end);
fprintf('Residence Time      = %.2f min   (Target >= 20)\n', res_time);
fprintf('Inlet Fill Degree   = %.1f %%     (Target 4–20%%)\n', F1);
fprintf('Biot Number         = %.3f       (Target < 0.2)\n', Bi_end);
fprintf('Froude Number       = %.5f\n', Fr_end);
fprintf('Critical Froude     = %.5f\n', Fr_crit_end);
fprintf('Fr / Fr_crit        = %.2f\n', Fr_end / Fr_crit_end);

% Energy/duty summary
fprintf('Cumulative Heat Duty   = %.2f kW\n', Q_total_power(end)/1000);
fprintf('Specific Energy to Bed = %.0f kJ/kg (Δh_pyro = 647 kJ/kg)\n', Q_spec(end)/1000);

if TP_end >= 640 && res_time >= 20 && F1 >= 4 && F1 <= 20 && Bi_end < 0.2 && Fr_end > Fr_crit_end
    fprintf('\n>> All Section 5 constraints are satisfied.\n');
else
    fprintf('\nXX One or more constraints are NOT satisfied:\n');
    if TP_end < 640, fprintf(' - Bed temperature too low\n'); end
    if res_time < 20, fprintf(' - Residence time too short\n'); end
    if F1 < 4 || F1 > 20, fprintf(' - Fill degree out of range\n'); end
    if Bi_end >= 0.2, fprintf(' - Biot number too high\n'); end
    if Fr_end <= Fr_crit_end, fprintf(' - Froude number not satisfied\n'); end
end
