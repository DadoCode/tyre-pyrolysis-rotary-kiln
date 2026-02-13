clear; clc;

% Baseline
params.ds    = 0.008;     % m
params.alpha = 5;         % -
params.Ts_in = 1523.15;   % K

% Ranges
ds_range    = [0.004 0.006 0.008 0.010 0.012];  % m
alpha_range = [1 2.5 5 7.5 10];                 % -
Ts_range    = [1100 1250 1400 1523 1550];       % K

% Storage
prof_ds     = cell(numel(ds_range),1);
prof_alpha  = cell(numel(alpha_range),1);
prof_Ts     = cell(numel(Ts_range),1);

%% 1) Susceptor diameter sweep
scalars_ds = zeros(numel(ds_range),4); 
for i = 1:numel(ds_range)
    params.ds = ds_range(i);
    [TyreT, SteelT, Conv, Ein_kJkg, ~, P] = runSusceptorModel(params);
    prof_ds{i}       = P;
    scalars_ds(i,:)  = [TyreT, SteelT, Conv, Ein_kJkg];
end
params.ds = 0.008;
[~, i_base_ds] = min(abs(ds_range - 0.008));

% Conversion
figure('Name','Diameter - Conversion','Position',[80,120,800,360]); hold on; grid on
for i = 1:numel(ds_range)
    lw = 1.3; if i==i_base_ds, lw=2; end
    plot(prof_ds{i}.x_norm, prof_ds{i}.C*100, 'LineWidth', lw, ...
        'DisplayName', sprintf('d_s = %.1f mm', ds_range(i)*1e3));
end
xlabel('x/L','FontSize',12); ylabel('Conversion [%]','FontSize',12);
title('Effect of Susceptor Diameter — Conversion','FontSize',14);
set(gca,'FontSize',11); ylim([0 105]);
legend('Location','bestoutside'); hold off

% Specific energy (kJ/kg)
figure('Name','Diameter - Specific Energy','Position',[120,180,800,360]); hold on; grid on
for i = 1:numel(ds_range)
    lw = 1.3; if i==i_base_ds, lw=2; end
    plot(prof_ds{i}.x_norm, prof_ds{i}.Qspec_kJ_per_kg, 'LineWidth', lw, ...
        'DisplayName', sprintf('d_s = %.1f mm', ds_range(i)*1e3));
end
xlabel('x/L','FontSize',12); ylabel('Cumulative Specific Energy [kJ/kg]','FontSize',12);
title('Effect of Susceptor Diameter — Specific Energy','FontSize',14);
set(gca,'FontSize',11);
legend('Location','bestoutside'); hold off

%% 2) Mass flow ratio sweep
scalars_alpha = zeros(numel(alpha_range),4);
for i = 1:numel(alpha_range)
    params.alpha = alpha_range(i);
    [TyreT, SteelT, Conv, Ein_kJkg, ~, P] = runSusceptorModel(params);
    prof_alpha{i}      = P;
    scalars_alpha(i,:) = [TyreT, SteelT, Conv, Ein_kJkg];
end
params.alpha = 5;
[~, i_base_alpha] = min(abs(alpha_range - 5));

% Conversion
figure('Name','Mass Ratio - Conversion','Position',[160,240,800,360]); hold on; grid on
for i = 1:numel(alpha_range)
    lw = 1.3; if i==i_base_alpha, lw=2; end
    plot(prof_alpha{i}.x_norm, prof_alpha{i}.C*100, 'LineWidth', lw, ...
        'DisplayName', sprintf('\\alpha = %.1f', alpha_range(i)));
end
xlabel('x/L','FontSize',12); ylabel('Conversion [%]','FontSize',12);
title('Effect of Mass Flow Ratio — Conversion','FontSize',14);
set(gca,'FontSize',11); ylim([0 105]);
legend('Location','bestoutside'); hold off

% Specific energy (kJ/kg)
figure('Name','Mass Ratio - Specific Energy','Position',[200,300,800,360]); hold on; grid on
for i = 1:numel(alpha_range)
    lw = 1.3; if i==i_base_alpha, lw=2; end
    plot(prof_alpha{i}.x_norm, prof_alpha{i}.Qspec_kJ_per_kg, 'LineWidth', lw, ...
        'DisplayName', sprintf('\\alpha = %.1f', alpha_range(i)));
end
xlabel('x/L','FontSize',12); ylabel('Cumulative Specific Energy [kJ/kg]','FontSize',12);
title('Effect of Mass Flow Ratio — Specific Energy','FontSize',14);
set(gca,'FontSize',11);
legend('Location','bestoutside'); hold off

%% 3) Inlet temperature sweep
scalars_Ts = zeros(numel(Ts_range),4);
for i = 1:numel(Ts_range)
    params.Ts_in = Ts_range(i);
    [TyreT, SteelT, Conv, Ein_kJkg, ~, P] = runSusceptorModel(params);
    prof_Ts{i}      = P;
    scalars_Ts(i,:) = [TyreT, SteelT, Conv, Ein_kJkg];
end
params.Ts_in = 1523.15;
[~, i_base_Ts] = min(abs(Ts_range - 1523));

% Conversion
figure('Name','Inlet Temp - Conversion','Position',[240,360,800,360]); hold on; grid on
for i = 1:numel(Ts_range)
    lw = 1.3; if i==i_base_Ts, lw=2; end
    plot(prof_Ts{i}.x_norm, prof_Ts{i}.C*100, 'LineWidth', lw, ...
        'DisplayName', sprintf('T_{s,in} = %d K', round(Ts_range(i))));
end
xlabel('x/L','FontSize',12); ylabel('Conversion [%]','FontSize',12);
title('Effect of Inlet Temperature — Conversion','FontSize',14);
set(gca,'FontSize',11); ylim([0 105]);
legend('Location','bestoutside'); hold off

% Specific energy (kJ/kg)
figure('Name','Inlet Temp - Specific Energy','Position',[280,420,800,360]); hold on; grid on
for i = 1:numel(Ts_range)
    lw = 1.3; if i==i_base_Ts, lw=2; end
    plot(prof_Ts{i}.x_norm, prof_Ts{i}.Qspec_kJ_per_kg, 'LineWidth', lw, ...
        'DisplayName', sprintf('T_{s,in} = %d K', round(Ts_range(i))));
    end
xlabel('x/L','FontSize',12); ylabel('Cumulative Specific Energy [kJ/kg]','FontSize',12);
title('Effect of Inlet Temperature — Specific Energy','FontSize',14);
set(gca,'FontSize',11);
legend('Location','bestoutside'); hold off

% Result tables (kJ/kg now)
ds_table = table(ds_range(:), ds_range(:)*1e3, scalars_ds(:,1), scalars_ds(:,2), scalars_ds(:,3)*100, scalars_ds(:,4), ...
    'VariableNames', {'d_s_m','d_s_mm','TyreT_out_K','SteelT_out_K','Conv_percent','Energy_kJ_per_kg'});
alpha_table = table(alpha_range(:), scalars_alpha(:,1), scalars_alpha(:,2), scalars_alpha(:,3)*100, scalars_alpha(:,4), ...
    'VariableNames', {'alpha','TyreT_out_K','SteelT_out_K','Conv_percent','Energy_kJ_per_kg'});
Ts_table = table(Ts_range(:), scalars_Ts(:,1), scalars_Ts(:,2), scalars_Ts(:,3)*100, scalars_Ts(:,4), ...
    'VariableNames', {'Ts_in_K','TyreT_out_K','SteelT_out_K','Conv_percent','Energy_kJ_per_kg'});

writetable(ds_table,    'PA_diameter.csv');
writetable(alpha_table, 'PA_massratio.csv');
writetable(Ts_table,    'PA_inlettemp.csv');

fprintf('\n=== Diameter results ===\n'); disp(ds_table);
fprintf('\n=== Mass ratio results ===\n'); disp(alpha_table);
fprintf('\n=== Inlet temperature results ===\n'); disp(Ts_table);