%% EI2436 Project 2 (T4)
clear; 
clc; 
close all;

%% STEP 1: Wave impedances 
% Computing the high-frequency, loss-free line-to-ground wave impedance of 
% the overhead line (OHL))
Z1 = 60*log(2*14/0.020); % overhead line: H = 14 m, rc = 20 mm

% Computing the coaxial wave impedance of the gas-insulated line (GIL)
Z2 = 60*log(0.200/0.020); % GIL: r1 = 200 mm, r0 = 20 mm (gas, eps_r = 1)

% Sets the bushing capacitance at the OHL-GIL junction and the ideal surge
% arrester protection level
C  = 300e-12; % bushing capacitance
Up = 500e3; % arrester protection level

%% STEP 2: Time grid 
% Sets the simulation time step. GIL is 30 m long and waves travel at the
% speed of light 3 x 10^8 m/s. The one-way travel time is tau = 0.1 us. 
dt  = 1e-9; % 1 ns
tau = 30/3e8; % one way
N   = round(tau/dt); % time steps for one way

% Creates the time vector t from 0 to 3 us in 1 ns steps and stores the
% total number of time points n
t   = 0:dt:3e-6; % at t = 0, the wave reaches the junction
n   = numel(t);

%% STEP 3: Incoming wave
% Defines the incoming voltage wave ui from T2 as a linear ramp from 0 up
% to the flashover voltage Ubd at breakdown time tbd.
% Once t > tbd, the insulator flashes over to a zero-impedance tower and
% chops the incoming wave to 0. 
Ubd = 1.0e6; % REPLACE WITH T2 values!!!
tbd = 0.5e-6; % REPLACE WITH T2 values!!!
ui  = Ubd*t/tbd; % linear ramp up to flashover voltage Ubd at tbd
ui(t > tbd) = 0; % chopped to 0 after flashover (zero-impedance tower)


%% STEP 4-7: Time stepping 
% Pre-calculates the transmission coefficient from OHL to GIL
alpha12 = 2*Z2/(Z1+Z2); % OHL to GIL
alpha21 = 2*Z1/(Z1+Z2); % GIL to OHL

% Pre-allocates 2 x n arrays (row1 = without C, row2 = with C)
ut = zeros(2,n); % total voltage at the OHL-GIL junction 
g = zeros(2,n);% forward-traveling wave launched from the junction into the GIL
uB = zeros(2,n); % voltage at the open end B of the GIL
iA = zeros(2,n); % current diverted through the surge arrester

for c = 1:2
    for k = 1:n
        %% STEP 4: Returning wave from the open end 
        % Looks up the wave w returning to the junction from the open end
        % B. A forward wave g takes N steps to reach the open end, reflects
        % with coefficient beta = +1 and takes another N steps to return. 
        if k > 2*N, w = g(c,k-2*N); 
        else, w = 0; 
        end
        
        %% STEP 5: Unclamped junction voltage 
        % Case 1: without C
        % By superposition, the junction voltage is the transmitted part of
        % the incoming OHL wave plus the transmitted part of the returning
        % GIL wave. 
        if c == 1
            ut(c,k) = alpha12*ui(k) + alpha21*w;   
        % Case 2: with C
        % For k > 1 uses forward-Euler integration of KCL at the junction
        elseif k > 1
            if k-1 > 2*N, wp = g(c,k-1-2*N); % wp = returning wave at previous time step (k-1)
            else, wp = 0; 
            end
            iin  = (2*ui(k-1) - ut(c,k-1))/Z1; % net current arriving from OHL 
            igil = (ut(c,k-1) - 2*wp)/Z2; % net current entering GIL
            ut(c,k) = ut(c,k-1) + dt/C*(iin - igil); % iin - igil is the current charging                    
        end

        %% STEP 6: Ideal surge arrester clamping 
        % Models the ideal arrester as an open switch below 500 kV that
        % clamps the junction voltage at Up = 500 kV whenever ut > Up. 
        if ut(c,k) > Up
            if c == 1 % without C, computes arrester current iA directly from KCL 
                iA(c,k) = (2*ui(k) - Up)/Z1 - (Up - 2*w)/Z2;
            else % with C
                iA(c,k) = C*(ut(c,k) - Up)/dt; 
            end
            ut(c,k) = Up;
        end

        %% STEP 7: Forward GIL wave & open-end voltage  
        g(c,k) = ut(c,k) - w; % extracts forward-traveling wave launched into GIL
        if k > N 
            uB(c,k) = 2*g(c,k-N); 
        end
    end
end

%% STEP 8: Print max values
% Finds the peak open-end voltage m and its time index km for both cases,
% then prints the peak open-end voltage, time, peak junction voltage, and
% peak arrester current. 
[max_uB_noC, idx1] = max(uB(1,:));
disp(['Without C, Max open end (kV): ', num2str(max_uB_noC/1e3)])
disp(['Without C, Time at max (us):  ', num2str(t(idx1)*1e6)])
disp(['Without C, Max junction (kV): ', num2str(max(ut(1,:))/1e3)])
disp(['Without C, Max arrester (kA): ', num2str(max(iA(1,:))/1e3)])

[max_uB_C, idx2] = max(uB(2,:));
disp(['With C, Max open end (kV): ', num2str(max_uB_C/1e3)])
disp(['With C, Time at max (us):  ', num2str(t(idx2)*1e6)])
disp(['With C, Max junction (kV): ', num2str(max(ut(2,:))/1e3)])
disp(['With C, Max arrester (kA): ', num2str(max(iA(2,:))/1e3)])

%% Plot results
figure;

% Top plot: without C (row 1)
subplot(2,1,1);
plot(t*1e6, ut(1,:)/1e3, 'b', t*1e6, uB(1,:)/1e3, 'r', 'LineWidth', 1.2);
yline(500, 'k--');
grid on;
xlabel('t [\mus]'); ylabel('u [kV]');
title('Task 4, without C');
legend('junction u_t (arrester)', 'open end u_B', '500 kV');

% Bottom plot: with C (row 2)
subplot(2,1,2);
plot(t*1e6, ut(2,:)/1e3, 'b', t*1e6, uB(2,:)/1e3, 'r', 'LineWidth', 1.2);
yline(500, 'k--');
grid on;
xlabel('t [\mus]'); ylabel('u [kV]');
title('Task 4, with C');
legend('junction u_t (arrester)', 'open end u_B', '500 kV');