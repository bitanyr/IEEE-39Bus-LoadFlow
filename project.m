% Newton-Raphson Load Flow Analysis for IEEE 39-bus System

% Step 1: Read input data
bus_data = readtable('Netdata_39bus.xlsx', 'Sheet', 'Bus_Data');
line_data = readtable('Netdata_39bus.xlsx', 'Sheet', 'Line_Data');

% Extract bus data and ensure column vectors
bus_numbers = bus_data.BusNO(:);
bus_types = bus_data.Type(:);
Vm = bus_data.Voltage(:); % Initial voltage magnitude (pu)
delta = bus_data.Degree(:) * pi / 180; % Initial angle (radians)
Pd = bus_data.PD_MW_(:) / 100; % Load active power (pu, base 100 MVA)
Qd = bus_data.QD_Mvar_(:) / 100; % Load reactive power (pu)
Pg = bus_data.PG_MW_(:) / 100; % Generator active power (pu)
Qg = bus_data.QG_Mvar_(:) / 100; % Initial generator reactive power (pu)
Qmin = bus_data.Qmin(:) / 100; % Min reactive power limit (pu)
Qmax = bus_data.Qmax(:) / 100; % Max reactive power limit (pu)

% Verify data size
N_bus = 39;
if height(bus_data) ~= N_bus
    error('Bus data has %d rows, expected %d', height(bus_data), N_bus);
end

% Identify bus types
slack_bus = find(bus_types == 1);
PV_buses = find(bus_types == 0 & Pg > 0);
PQ_buses = find(bus_types == 0 & Pg == 0);

% Specified values for PV and slack buses
Vm_spec = Vm; % Specified voltage magnitudes for PV and slack buses

% Initialize dynamic bus types (0: PQ, 1: PV, 2: slack)
bus_current_type = zeros(N_bus, 1);
bus_current_type(slack_bus) = 2;
bus_current_type(PV_buses) = 1;
bus_current_type(PQ_buses) = 0;

% Initialize Qspec for all buses
Qspec = zeros(N_bus, 1);
for i = PQ_buses'
    Qspec(i) = -Qd(i); % Initial Qspec for PQ buses
end

% Step 2: Form Ybus matrix and extract shunt susceptances
Ybus = zeros(N_bus, N_bus);
Bsh = zeros(N_bus, 1); % Shunt susceptance per bus (pu)
for k = 1:height(line_data)
    i = line_data.Bus1(k);
    j = line_data.Bus2(k);
    R = line_data.R_p_u_(k);
    X = line_data.X_p_u_(k);
    B_half = line_data.HalfB_p_u_(k);
    Z = R + 1i * X;
    Y_series = 1 / Z;
    Ysh = 1i * B_half;
    Ybus(i,i) = Ybus(i,i) + Y_series + Ysh;
    Ybus(j,j) = Ybus(j,j) + Y_series + Ysh;
    Ybus(i,j) = Ybus(i,j) - Y_series;
    Ybus(j,i) = Ybus(j,i) - Y_series;
    % Accumulate shunt susceptance
    Bsh(i) = Bsh(i) + B_half;
    Bsh(j) = Bsh(j) + B_half;
end
G = real(Ybus);
B = imag(Ybus);

% Step 3: Newton-Raphson iterations
max_iter = 50;
max_reductions = 50;
reduction_count = 0;
Qd_factor = 1; % Factor to reduce reactive load if not converged
converged = false;

while ~converged && reduction_count <= max_reductions
    for iter = 1:max_iter
        % Calculate P_calc and Q_calc
        P_calc = zeros(N_bus, 1);
        Q_calc = zeros(N_bus, 1);
        for i = 1:N_bus
            for j = 1:N_bus
                theta_ij = delta(i) - delta(j);
                P_calc(i) = P_calc(i) + Vm(i) * Vm(j) * (G(i,j) * cos(theta_ij) + B(i,j) * sin(theta_ij));
                Q_calc(i) = Q_calc(i) + Vm(i) * Vm(j) * (G(i,j) * sin(theta_ij) - B(i,j) * cos(theta_ij));
            end
        end

        % Check Q limits for PV buses and switch to PQ if violated
        bus_converted = false;
        for i = find(bus_current_type == 1)'
            Qg_val = Q_calc(i) + Qd(i) * Qd_factor;
            if Qg_val > Qmax(i)
                bus_current_type(i) = 0;
                Qspec(i) = Qmax(i) - Qd(i) * Qd_factor;
                fprintf('Bus %d: PV→PQ (Qg_val=%.3f pu)\n', i, Qg_val);
                bus_converted = true;
            elseif Qg_val < Qmin(i)
                bus_current_type(i) = 0;
                Qspec(i) = Qmin(i) - Qd(i) * Qd_factor;
                fprintf('Bus %d: PV→PQ (Qg_val=%.3f pu)\n', i, Qg_val);
                bus_converted = true;
            end
        end
        if bus_converted
            break; % Restart iteration to rebuild equations
        end

        % Update current PQ buses
        current_PQ = find(bus_current_type == 0);

        % Set Qspec for original PQ buses
        for i = PQ_buses'
            Qspec(i) = -Qd(i) * Qd_factor;
        end

        % Compute mismatches
        dP = zeros(N_bus, 1);
        dQ = zeros(N_bus, 1);
        non_slack = setdiff(1:N_bus, slack_bus);
        for i = non_slack
            dP(i) = (Pg(i) - Pd(i)) - P_calc(i);
        end
        for i = current_PQ'
            dQ(i) = Qspec(i) - Q_calc(i);
        end

        % Form mismatch vector
        mismatch = [dP(non_slack); dQ(current_PQ)];

        % Check convergence
        if max(abs(mismatch)) < 1e-4
            % Verify PV bus Q limits before final convergence
            Q_violated = false;
            for i = find(bus_current_type == 1)'
                Qg_val = Q_calc(i) + Qd(i) * Qd_factor;
                if Qg_val > Qmax(i)
                    bus_current_type(i) = 0;
                    Qspec(i) = Qmax(i) - Qd(i) * Qd_factor;
                    fprintf('Bus %d: PV→PQ post-convergence (Qg_val=%.3f pu)\n', i, Qg_val);
                    Q_violated = true;
                elseif Qg_val < Qmin(i)
                    bus_current_type(i) = 0;
                    Qspec(i) = Qmin(i) - Qd(i) * Qd_factor;
                    fprintf('Bus %d: PV→PQ post-convergence (Qg_val=%.3f pu)\n', i, Qg_val);
                    Q_violated = true;
                end
            end
            if ~Q_violated
                converged = true;
            end
            break;
        end

        % Form Jacobian matrix
        n_non_slack = length(non_slack);
        n_current_PQ = length(current_PQ);
        J = zeros(n_non_slack + n_current_PQ, n_non_slack + n_current_PQ);

        % J11: ∂P/∂δ
        for idx_i = 1:n_non_slack
            i = non_slack(idx_i);
            for idx_j = 1:n_non_slack
                j = non_slack(idx_j);
                if i == j
                    J(idx_i, idx_j) = -Q_calc(i) - B(i,i) * Vm(i)^2;
                else
                    theta_ij = delta(i) - delta(j);
                    J(idx_i, idx_j) = Vm(i) * Vm(j) * (G(i,j) * sin(theta_ij) - B(i,j) * cos(theta_ij));
                end
            end
        end

        % J12: ∂P/∂V for current_PQ buses
        for idx_i = 1:n_non_slack
            i = non_slack(idx_i);
            for idx_k = 1:n_current_PQ
                k = current_PQ(idx_k);
                if i == k
                    J(idx_i, n_non_slack + idx_k) = P_calc(i) / Vm(i) + G(i,i) * Vm(i);
                else
                    theta_ik = delta(i) - delta(k);
                    J(idx_i, n_non_slack + idx_k) = Vm(i) * (G(i,k) * cos(theta_ik) + B(i,k) * sin(theta_ik));
                end
            end
        end

        % J21: ∂Q/∂δ for current_PQ buses
        for idx_m = 1:n_current_PQ
            m = current_PQ(idx_m);
            for idx_j = 1:n_non_slack
                j = non_slack(idx_j);
                if m == j
                    J(n_non_slack + idx_m, idx_j) = P_calc(m) - G(m,m) * Vm(m)^2;
                else
                    theta_mj = delta(m) - delta(j);
                    J(n_non_slack + idx_m, idx_j) = -Vm(m) * Vm(j) * (G(m,j) * cos(theta_mj) + B(m,j) * sin(theta_mj));
                end
            end
        end

        % J22: ∂Q/∂V for current_PQ buses
        for idx_m = 1:n_current_PQ
            m = current_PQ(idx_m);
            for idx_k = 1:n_current_PQ
                k = current_PQ(idx_k);
                if m == k
                    J(n_non_slack + idx_m, n_non_slack + idx_k) = Q_calc(m) / Vm(m) - B(m,m) * Vm(m);
                else
                    theta_mk = delta(m) - delta(k);
                    J(n_non_slack + idx_m, n_non_slack + idx_k) = Vm(m) * (G(m,k) * sin(theta_mk) - B(m,k) * cos(theta_mk));
                end
            end
        end

        % Solve for corrections
        corrections = J \ mismatch;
        delta(non_slack) = delta(non_slack) + corrections(1:n_non_slack);
        Vm(current_PQ) = Vm(current_PQ) + corrections(n_non_slack+1:end);

        % Enforce specified Vm for PV and slack buses
        Vm(bus_current_type == 1) = Vm_spec(bus_current_type == 1);
        Vm(slack_bus) = Vm_spec(slack_bus);
    end

    % Handle divergence
    if ~converged
        Qd_factor = Qd_factor * 0.99;
        reduction_count = reduction_count + 1;
        fprintf('Reduction %d: Not converged, reducing Qd by 1%%, new factor = %.4f\n', reduction_count, Qd_factor);
    end
end

if ~converged
    error('Load flow did not converge after %d reductions of Qd.', max_reductions);
end

% Calculate Qg for PV buses and Pg, Qg for slack bus
for i = find(bus_current_type == 1)'
    Qg(i) = Q_calc(i) + Qd(i) * Qd_factor;
end
Pg(slack_bus) = P_calc(slack_bus) + Pd(slack_bus);
Qg(slack_bus) = Q_calc(slack_bus) + Qd(slack_bus) * Qd_factor;

% Calculate shunt reactive power (Mvar)
Qsh_Mvar = -Vm.^2 .* Bsh * 100; % Qsh = -Vi^2 * Bsh (pu) * 100 to Mvar

% Step 4: Calculate line flows and losses
P_flow_from = zeros(height(line_data), 1);
Q_flow_from = zeros(height(line_data), 1);
P_flow_to = zeros(height(line_data), 1);
Q_flow_to = zeros(height(line_data), 1);
P_loss = zeros(height(line_data), 1);
Q_loss = zeros(height(line_data), 1);

for k = 1:height(line_data)
    i = line_data.Bus1(k);
    j = line_data.Bus2(k);
    R = line_data.R_p_u_(k);
    X = line_data.X_p_u_(k);
    B_half = line_data.HalfB_p_u_(k);
    Y_series = 1 / (R + 1i * X);
    Ysh = 1i * B_half;
    Vi = Vm(i) * exp(1i * delta(i));
    Vj = Vm(j) * exp(1i * delta(j));
    I_ij = (Vi - Vj) * Y_series + Vi * Ysh;
    I_ji = (Vj - Vi) * Y_series + Vj * Ysh;
    S_ij = Vi * conj(I_ij) * 100; % Convert to MW and Mvar
    S_ji = Vj * conj(I_ji) * 100;
    P_flow_from(k) = real(S_ij);
    Q_flow_from(k) = imag(S_ij);
    P_flow_to(k) = real(S_ji);
    Q_flow_to(k) = imag(S_ji);
    P_loss(k) = P_flow_from(k) + P_flow_to(k);
    Q_loss(k) = Q_flow_from(k) + Q_flow_to(k);
end

% Step 5: Prepare output data
% Ensure all variables are column vectors
bus_numbers = bus_numbers(:);
Vm = Vm(:);
delta = delta(:);
Pd = Pd(:);
Qd = Qd(:);
Pg = Pg(:);
Qg = Qg(:);
Qsh_Mvar = Qsh_Mvar(:);



% Bus_Voltage sheet
bus_voltage_table = table(bus_numbers, Vm, delta * 180/pi, Pd * 100, Qd * 100 * Qd_factor, Pg * 100, Qg * 100, Qsh_Mvar, ...
    'VariableNames', {'Bus_No', 'Vm', 'delta', 'Pd_MW', 'Qd_Mvar', 'Pg_MW', 'Qg_Mvar', 'Qsh_Mvar'});

% Line_Flow sheet
line_flow_table = table(line_data.Bus1, line_data.Bus2, P_flow_from, Q_flow_from, P_flow_to, Q_flow_to, P_loss, Q_loss, ...
    'VariableNames', {'Bus_From', 'Bus_To', 'MW_sending', 'Mvar_sending', 'MW_receiving', 'Mvar_receiving', 'MW_loss', 'Mvar_loss'});

% Student Info
student_info = {'Name', 'Student ID', 'Project completion date', 'Project submission date'; ...
                'Bita Nayeri', '401249070', '1404/03/07', '1404/03/10'};

% Write to Result.xls
writetable(bus_voltage_table, 'Result.xls', 'Sheet', 'Bus_Voltage');
writetable(line_flow_table, 'Result.xls', 'Sheet', 'Line_Flow');
writecell(student_info, 'Result.xls', 'Sheet', 'Student Info');

disp('Load flow analysis completed. Results written to Result.xls');
if Qd_factor < 1
    fprintf('Reactive loads were reduced by %.2f%% to achieve convergence.\n', (1 - Qd_factor) * 100);
end

% --- Step 6: Plotting Results (Automated for GitHub) ---
figure('Name', 'Load Flow Results', 'Position', [100, 100, 1200, 400]);

% 1. Voltage Profile
subplot(1, 2, 1);
bar(bus_numbers, Vm, 'FaceColor', [0.2 0.4 0.8]);
title('Voltage Profile (pu)');
xlabel('Bus Number');
ylabel('Voltage Magnitude (pu)');
yline(1.05, '--r', 'Max Limit (1.05 pu)');
yline(0.95, '--r', 'Min Limit (0.95 pu)');
grid on;
ylim([0.9 1.1]);

% 2. Active Power Line Losses
subplot(1, 2, 2);
bar(1:height(line_data), P_loss, 'FaceColor', [0.8 0.3 0.3]);
title('Active Power Line Losses (MW)');
xlabel('Line Index');
ylabel('Power Loss (MW)');
grid on;

% Save figure to disk automatically
if ~exist('results', 'dir')
    mkdir('results');
end
saveas(gcf, 'results/Voltage_Profile.png');
disp('Plots generated and saved to /results folder.');