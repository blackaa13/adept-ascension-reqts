%% Adept Ascension Product Line — Design Simulation
% ---- VERSION: TRILLIUM TOWERS ----
% Building: 11 floors (10 upper floors @ 4.0 m floor-to-floor = 40.0 m rise)
% Peak Load:     600 passengers/hour sustained for 60 minutes (Poisson arrivals)
% Baseline: 3-Car MRL Gearless Traction, 2.0 m/s, Destination Dispatch
% Exercise assumption: equations and some tools available to achieve the <1hr analysis turnaround
% Reference "The Effect of the Number of Elevators in a Group and the Landing Call Allocation
%   Algorithm on the Upper Performance Limit of Desintation Group Control", Lutfi Al-sharif

clear; clc; close all;

%% System Parameters and Inputs
v_rated  = 2.0;         % Contract speed [m/s]
a_rated  = 1.0;         % Acceleration [m/s^2] NGT 1m/s2
j_rated  = 1.3;         % Jerk [m/s^3]
t_door   = 4.4;         % Door open + close cycle time (1100 mm center open, dual panel) [s]
t_pax    = 1.0;         % Per-passenger boarding or alighting time [s]
pax_wt   = 75.0;        % Passenger weight [kg], ISO8100-30
cab_wt   = [1350, 1600, 1800];      % Standard cabs
max_cap  = floor(cab_wt./pax_wt);   % 1350kg cab, 1600kg cab
cap_derate  = 0.75;     % Derating for comfortable loading
P_cap    = (max_cap(1)*cap_derate + 2*max_cap(2)*cap_derate)/3;           % Practical max passengers per trip - updated for 1 1600kg, 2 1350kg
dd_factor = 0.72;       % est Destination Dispatch efficiency factor (fewer stops). This is more realistic than the idealized optimal benchmark

% CUSTOMER PARAMETERS
customer_name   = ' Trillium Towers ';
UF       = 10;          % Number of upper floors served above main lobby
df       = 4.0;         % Floor-to-floor height [m]
RTT_seed = UF*8;        % Seed to num floors times 8s, rough start
peak_pax  = 600;         % 600 pax/hr peak


% kinematic flight time (with jerk & acceleration ramps)
d_crit = (v_rated^2 / a_rated) + (v_rated * a_rated / j_rated); %reach constant speed
t_loss_per_stop = (v_rated / a_rated) + (a_rated / j_rated); % Kinematic delay vs. cruising

%% RTT & Queuing Curves Across Arrival Rates (300 to 1200 pax/hr)
arrival_rates_hr = 300:50:1200;
car_counts = [2, 3, 4]; % test to find car count for design

WT95_matrix = zeros(length(car_counts), length(arrival_rates_hr));
AWT_matrix  = zeros(length(car_counts), length(arrival_rates_hr));
rho_matrix  = zeros(length(car_counts), length(arrival_rates_hr));

% Max handling capacity at full practical cab fill
H_max   = UF - sum(((1:(UF-1)) / UF).^P_cap); % Eqn 6
S_max   = dd_factor * UF * (1 - (1 - 1/UF)^P_cap); % Eqn 9
%S_max   = (UF/car_counts(2)) * (1 - (1 - car_counts(2)/UF)^P_cap); % Idealised Optimal Benchmark
RTT_max = 2 * ((H_max * df / v_rated) + t_loss_per_stop) ...
          + (S_max + 1) * (t_door + t_loss_per_stop) ...
          + 2 * P_cap * t_pax;    % Eqn. (7)

% Car study
for c_idx = 1:length(car_counts)
    N = car_counts(c_idx);
    cap_hr_max = (60*60 * N * P_cap) / RTT_max; % theoretical capacity at max RTT
    fprintf(' %d Cars (Max RTT : %.1f s per car): est. max capacity %.1f pax/hr\n', N, RTT_max, cap_hr_max);
    for r_idx = 1:length(arrival_rates_hr)
        lam_hr = arrival_rates_hr(r_idx);
        lam_s  = lam_hr / 3600;

        % Fixed-point iteration for operating RTT and passengers per trip (P)
        RTT = RTT_seed;
        max_iter = 20;
        for iter = 1:max_iter
            UPPINT = RTT / N; % Up-peak interval
            P = min(P_cap, max(1.0, lam_s * UPPINT));
            H = UF - sum(((1:(UF-1)) / UF).^P); % Eqn (6)
            S_dd = dd_factor * UF * (1 - (1 - 1/UF)^P); % Eqn 9

            t_flight = 2 * ((H * df / v_rated) + t_loss_per_stop);
            t_stops  = (S_dd + 1) * (t_door + t_loss_per_stop);
            t_xfer   = 2 * P * t_pax;
            RTT      = t_flight + t_stops + t_xfer;
        end

        rho = lam_hr / cap_hr_max; % Utilization factor
        rho_matrix(c_idx, r_idx) = rho;

        % M/G/c + Destination Dispatch batch wait approximation
        UPPINT = RTT / N;
        if rho < 0.95
            mean_adj = 0.425; % slightly less than mean
            c_a2  = 1.0; % Poisson arrival
            c_s2  = 0.01 % service sqd coeff of variation
            varb  = (c_a2+c_s2)/2;
            % Kingman Variability Utilization Time model
            awt = mean_adj * UPPINT + (rho^2 / (1 - rho)) * (UPPINT * varb);
            sigma_w = (UPPINT*1.4)/sqrt(12); % Include jitter on std dev, not perfect
            z_95 = 1.65;  % upper tail, 95th pct
            wt95 = awt + z_95 * (0.38 * UPPINT + (rho / (1 - rho)) * RTT_max/10);
        else
            awt = 999; % pin to a max
            wt95 = 999; % pin to a max
        end
        AWT_matrix(c_idx, r_idx)  = awt;
        WT95_matrix(c_idx, r_idx) = min(wt95, 900);
    end
end

idx_600 = find(arrival_rates_hr == 600);
baseline_car_count = car_counts(min(find(WT95_matrix(:,idx_600)<120)));
fprintf('*** BASELINE CAR COUNT ***            : %d CARS\n', baseline_car_count);

%% Print BoTE Design Point Summary (600 pax/hr, 3 Cars)

lam_pax = peak_pax / 3600;

RTT_op = RTT_seed;
for iter = 1:max_iter
    UPPINT_op = RTT_op / baseline_car_count;
    P_op = lam_pax * UPPINT_op;
    H_op = UF - sum(((1:(UF-1)) / UF).^P_op);
    S_op = dd_factor * UF * (1 - (1 - 1/UF)^P_op);
    t_flt_op  = 2 * ((H_op * df / v_rated) + t_loss_per_stop);
    t_stp_op  = (S_op + 1) * (t_door + t_loss_per_stop);
    t_xfr_op  = 2 * P_op * t_pax;
    RTT_op    = t_flt_op + t_stp_op + t_xfr_op;
end

%% Summarize it
fprintf('=================================================================\n');
fprintf(' ADEPT ASCENSION — ANALYTICAL SIZING SUMMARY \n');
fprintf('=================================================================\n');
fprintf(' Critical Speed Distance (d_crit) : %.2f m (Floor height: %.1f m)\n', d_crit, df);
fprintf(' Operating Interval (UPPINT)      : %.1f s (2.0 m/s)\n', RTT_op/baseline_car_count);
fprintf(' Avg Passengers per Trip (P)      : %.2f pax (Cap: %d pax)\n', P_op, P_cap);
fprintf(' Expected Reversal Floor (H)      : %.2f of %d upper floors\n', H_op, UF);
fprintf(' Expected Stops (S_DD)            : %.2f stops/trip\n', S_op);
fprintf(' Operating Round-Trip Time (RTT)  : %.1f s (Flight: %.1fs | Stops: %.1fs | Xfer: %.1fs)\n', ...
        RTT_op, t_flt_op, t_stp_op, t_xfr_op);
fprintf(' 3-Car Utilization (rho)          : %.1f %%\n', rho_matrix(2, idx_600)*100);
fprintf(' Est. Average Wait Time (AWT)     : %.1f s\n', AWT_matrix(2, idx_600));
fprintf(' Est. 95th-Pct Wait Time (WT95)   : %.1f s (Requirement: <= 120.0 s)\n', WT95_matrix(2, idx_600));
fprintf('=================================================================\n\n');

%% Make a nice customer Badge
function add_project_badge(fig_handle, customer_name)
    % Creates a subtle normalized overlay axes in the bottom-right corner
    ax_badge = axes('Parent', fig_handle, 'Position', [0, 0, 1, 1], ...
                    'Visible', 'off', 'HitTest', 'off');
    text(0.985, 0.022, customer_name, ...
         'Parent', ax_badge, ...
         'Units', 'normalized', ...
         'HorizontalAlignment', 'right', ...
         'VerticalAlignment', 'bottom', ...
         'FontSize', 10, ...
         'FontWeight', 'bold', ...
         'Color', [0.15, 0.22, 0.35], ...
         'BackgroundColor', [0.95, 0.96, 0.98], ...
         'EdgeColor', [0.45, 0.52, 0.62], ...
         'LineWidth', 1.0, ...
         'Margin', 4);
endfunction

% Pretty colors
c_navy   = [0.11, 0.24, 0.45];
c_teal   = [0.00, 0.55, 0.55];
c_coral  = [0.85, 0.33, 0.15];
c_amber  = [0.90, 0.62, 0.00];
c_slate  = [0.45, 0.50, 0.56];

fig_size = [100, 100, 960, 620];

%% ========================================================================
%   PLOT 95th-Percentile Wait Time vs. Arrival Rate
%% ========================================================================
fig1 = figure('Position', fig_size, 'Color', 'w');
set(gca, 'Position', [0.10, 0.14, 0.84, 0.77]);
hold on; grid on; box on;

plot(arrival_rates_hr, WT95_matrix(1,:), '--o', 'Color', c_coral, 'LineWidth', 2.0, 'MarkerSize', 5);
plot(arrival_rates_hr, WT95_matrix(2,:), '-s',  'Color', c_navy,  'LineWidth', 2.8, 'MarkerSize', 6, 'MarkerFaceColor', c_navy);
plot(arrival_rates_hr, WT95_matrix(3,:), '-.^', 'Color', c_teal,  'LineWidth', 2.0, 'MarkerSize', 5);
plot([300, 1200], [120, 120], ':r', 'LineWidth', 1.8);
plot([600, 600], [0, 260], '--k', 'LineWidth', 1.2);
plot(600, WT95_matrix(2, idx_600), 'o', 'MarkerSize', 10, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', c_amber, 'LineWidth', 1.6);

ylim([0, 260]); xlim([300, 1200]);
title('95th-Percentile Wait Time vs. Arrival Rate (2.0 m/s Destination Dispatch)', 'FontSize', 13, 'FontWeight', 'bold');
xlabel('Passenger Arrival Rate (passengers / hour)', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('95th-Percentile Wait Time, WT_{95} (s)', 'FontSize', 11, 'FontWeight', 'bold');
legend({'2 Cars (DD)', '3 Cars (DD)', '4 Cars (DD)', '120 s Requirement Cap', '600 pax/hr Design Load'}, ...
       'Location', 'northwest', 'FontSize', 10);
text(615, WT95_matrix(2, idx_600) - 10, sprintf('Design Point: %.0f s (600 pax/hr)', WT95_matrix(2, idx_600)), ...
     'FontSize', 10.5, 'FontWeight', 'bold', 'Color', c_navy);
set(gca, 'FontSize', 10.5, 'LineWidth', 1.1);

add_project_badge(fig1, customer_name);
print(fig1, 'plot1_wait_time_vs_arrival_rate.png', '-dpng', '-r300');
print(fig1, 'plot1_wait_time_vs_arrival_rate.pdf', '-dpdf');

