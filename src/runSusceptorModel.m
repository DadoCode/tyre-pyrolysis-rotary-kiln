function [TyreT_outK, SteelT_outK, Conv_out, Ein_kJ_per_kg, ResTime_min, profiles] = runSusceptorModel(params)

    %% === FIXED PARAMETERS ===
    L  = 1.5;
    Nx = 300;
    x  = linspace(0, L, Nx);
    dx = x(2) - x(1);
    x_norm = x / L;

    % Temperatures
    T0    = 300;                  % K (tyre & gas)
    T_SS0 = params.Ts_in;         % K (parametrised)

    % Mass flow rates
    mP0   = 20 / 3600;            % kg/s (tyre)
    mSS0  = params.alpha * mP0;   % kg/s (steel) 
    mG0   = 3.6 / 3600;           % kg/s (N2)

    % Properties
    cpP   = 1500;
    cp_SS = 468;
    cpG   = 1040;
    sigma = 5.670e-8;
    EPS   = 0.85;
    k_eff = 30;                   % W/m^2-K (effective contact)
    Dh_pyro = 647e3;              % J/kg
    yVG   = 0.69;

    A       = 8.7e10;             % 1/s
    E       = 159e3;              % J/mol
    R       = 8.314;              % J/mol-K
    n_react = 3.08;

    VF_rad = 0.4;

    % Convection
    k_g = 0.04;
    d_p = 0.004;
    Nu  = 5;
    h   = Nu * k_g / d_p;         % W/m^2-K

    % Kiln parameters (for vP & residence time)
    inclination_deg = 0.5;  rpm = 1.2;  D_kiln = 0.4;
    inclination_rad = deg2rad(inclination_deg);
    omega = 2 * pi * rpm / 60;
    k_slip = 0.4;
    vP = k_slip * D_kiln * omega * sin(inclination_rad);
    res_time = L / vP;            % s

    %% === PARTICLE & CONTACT AREA  ===
    d_SS = params.ds;             % [m]
    rho_SS = 7800;
    V_particle = (pi/6) * d_SS^3;
    N_per_m = (mSS0 / vP) / (rho_SS * V_particle);   % #/m
    A_particle = pi * (d_SS/2)^2;                     % m^2 (projected)
    fill_factor = 0.03;
    A_contact_base = N_per_m * A_particle * fill_factor; % m^2 per axial m

    %% === INITIALIZATION ===
    TP    = zeros(1, Nx);  TP(1)    = T0;     
    T_SS  = zeros(1, Nx);  T_SS(1)  = T_SS0;  
    TG    = zeros(1, Nx);  TG(1)    = T0;     
    C     = zeros(1, Nx);              
    mP    = zeros(1, Nx);  mP(1)    = mP0;

    % Heat terms (W/m)
    q_cond_all   = zeros(1, Nx);
    q_rad_all    = zeros(1, Nx);
    q_conv_all   = zeros(1, Nx);
    q_total_all  = zeros(1, Nx);

    % Cumulative (rectangle rule to match your earlier approach)
    Q_total_power = zeros(1, Nx);   % [W]
    Q_spec        = zeros(1, Nx);   % [J/kg]

    %% === MAIN LOOP ===
    for i = 2:Nx
        A_contact_local = A_contact_base;

        % Kinetics
        rate = (yVG * mP(i-1)) * A * exp(-E / (R * TP(i-1))) * (1 - C(i-1))^n_react;   % kg/s per m

        % Heat transfer (steel -> bed plus gas coupling)
        q_cond = k_eff * (T_SS(i-1) - TP(i-1)) * A_contact_local;                       
        q_rad  = VF_rad * EPS * sigma * (T_SS(i-1)^4 - TP(i-1)^4) * A_contact_local;    
        q_conv = h * A_contact_local * (TG(i-1) - TP(i-1));                              
        q_total = max(0, q_cond + q_rad + q_conv);                                       % W/m

        % Gas heating (steel -> gas via same h)
        dTGdx = (h * A_contact_local * (T_SS(i-1) - TG(i-1))) / (mG0 * cpG);            % K/m

        % Loggers
        q_cond_all(i)  = q_cond;
        q_rad_all(i)   = q_rad;
        q_conv_all(i)  = q_conv;
        q_total_all(i) = q_total;

        % Cumulative
        Q_total_power(i) = Q_total_power(i-1) + q_total * dx;         % (W/m)*m = W
        Q_spec(i)        = Q_spec(i-1)        + (q_total/mP0) * dx;   % [(W/m)/(kg/s)]*m = J/kg

        % Mass & energy balances
        dmdx  = -rate;
        mP(i) = max(1e-9, mP(i-1) + dmdx * dx);   % guard

        dTPdx = (q_total - rate * Dh_pyro) / (mP(i) * cpP);
        TP(i) = min(T_SS(i-1), TP(i-1) + dTPdx * dx);

        dTSSdx  = - (q_cond + q_rad + q_conv) / (mSS0 * cp_SS);
        T_SS(i) = T_SS(i-1) + dTSSdx * dx;

        TG(i) = TG(i-1) + dTGdx * dx;

        dCdx  = rate / (yVG * mP0);
        C(i)  = min(1, C(i-1) + dCdx * dx);
    end

    %% === SCALAR RETURNS ===
    TyreT_outK     = TP(end);
    SteelT_outK    = T_SS(end);
    Conv_out       = C(end);
    Ein_kJ_per_kg  = Q_spec(end) / 1000;       % *** specific energy [kJ/kg] ***
    ResTime_min    = res_time / 60;            % min

    %% === PROFILE RETURNS ===
    profiles.x_norm           = x_norm;
    profiles.TP_K             = TP;
    profiles.TSS_K            = T_SS;
    profiles.TG_K             = TG;
    profiles.C                = C;
    profiles.Qspec_kJ_per_kg  = Q_spec/1000;   % for plotting
    profiles.Qpower_kW        = Q_total_power/1000; % (sizing)
end