%%>SIR_FixedStateBothEnds_Anderson(1e-6,250,5, 1e6,u);
function [Sol,Fevals] = SIR_FixedStateBothEnds_Anderson(tol,MaxFevals,M,Droptol,u)
% Input tol specifies the absolute convergence tolerance.
% Input MaxFevals specifies the maximum allowable number of function
% evaluations for the inner problem before termination if convergence
% is not achieved.
% Input M determines the maximum number of previous iterations
% retained in the Anderson acceleration scheme.
% Input Droptol specifies the maximum allowable condition number
% of the matrix dG.
% Weight parameter C_2 = a_2/a_1.
%Optimal lockdown control u
%% Set-up

parameters.Tfinal = 400; % Final simulation time
Tfinal = parameters.Tfinal; 
parameters.M=M;
parameters.dt =0.1; % Number of time discretisation nodes
parameters.N = Tfinal/parameters.dt+1; %Number of nodes in time discretisation
parameters.omega = 0.9; % Relaxation parameter for control updates
parameters.tol = tol;% Convergence tolerance for the inner FBSM
parameters.MaxFevals = MaxFevals;% Maximum function evaluations for the inner problem
parameters.u=u; % lockdown control take as input

%% Anderson Acceleration Parameters
parameters.Droptol = Droptol;% Maximum allowable condition number of dG


%Model parameters
parameters.beta= 0.3;% Transmission rate
parameters.gamma=0.1;% Recovery rate
parameters.a1 =5; % Weight assigned to new infections
parameters.a2 =1;% Weight assigned to intervention cost

%% Adaptive Forward-Backward Sweep Method Parameters
SecantTol = 1e-6; % Convergence tolerance for the secant method
s =0.2 ;% Prescribed terminal value of the cumulative isolation resource
parameters.theta1 =0;% First initial guess for the terminal adjoint variable
theta1 = parameters.theta1; 
parameters.theta2  =1;% Second initial guess for the terminal adjoint variable
theta2 = parameters.theta2; 

%% Initialization

CumulativeFevals = 0;% Total function evaluations across all FBSM runs

%% First Secant Iteration
% Solve the optimal control problem using the first initial guess
%Generate first secant method value using first initial guess for
[z1,Fevals]  = Sweeps_Anderson(theta1,parameters); 
CumulativeFevals = CumulativeFevals + Fevals; 
% Compute the deviation from the prescribed terminal resource constraint
Va = z1(end,5)-s; 

[z2,Fevals] = Sweeps_Anderson(theta2,parameters);
CumulativeFevals = CumulativeFevals + Fevals;
%% Second Secant Iteration
Vb = z2(end,5)-s;


%% Secant Method for Terminal Condition Satisfaction%Perform Secant method
SecantErr = inf; % Initialize secant convergence error
while SecantErr > SecantTol

if (abs(Va) > abs(Vb)) % Retain the estimate with the smaller absolute residual
    temp1 = theta1;
    theta1 = theta2;
    theta2 = temp1;
    temp2 = Va;
    Va = Vb;
    Vb = temp2;
end
 
d = Va*(theta2-theta1)/(Vb-Va); %Secant calculation
 % Update the previous estimates and residuals
theta2 = theta1;
% Solve the optimal control problem with the updated terminal guess
Vb = Va;
theta1 = theta1-d; 
[z,Fevals] = Sweeps_Anderson(theta1,parameters); %Solve system with updated theta1
Va = z(end,5) - s;
% Update the secant convergence error
SecantErr = abs(Va);
% Accumulate the total number of function evaluations
CumulativeFevals = CumulativeFevals + Fevals;

    
end
%% Store Numerical Solution
Sol=z;% Store the converged solution
Fevals = CumulativeFevals;% Total function evaluations




%% Plot Epidemic Dynamics and Resource Consumption

figure;

% (A) Susceptible population
subplot(2,2,1)
hold on
plot(z(:,1),z(:,2),'-r','LineWidth',1.5);
grid on;

% (B) Total prevalence and isolated population
subplot(2,2,2)
hold on
plot(z(:,1),z(:,3)+z(:,4),'-r','LineWidth',1.5); % Total prevalence
yyaxis right
plot(z(:,1),z(:,4),':r','LineWidth',1.5);        % Isolated population
grid on;

% (C) Cumulative isolation resource consumption
subplot(2,2,3)
hold on
yyaxis right
plot(z(:,1),z(:,5)*100,'-r','LineWidth',1.5);
grid on;

% (D) Optimal isolation control
subplot(2,2,4)
hold on
yyaxis right
plot(z(:,1),z(:,6),'-r','LineWidth',1.5);
grid on;