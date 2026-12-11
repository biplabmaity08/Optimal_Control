%%SIR_FixedStateBothEnds_Anderson(1e-6, 1000, 2, 1e6);
function [Sol,Fevals] = SIR_FixedStateBothEnds_Anderson(tol,MaxFevals,M,Droptol)

%% Set-up
parameters.Tfinal = 400;
Tfinal = parameters.Tfinal;
parameters.dt =0.1;
parameters.N = Tfinal/parameters.dt+1;
parameters.omega = 0.9;
parameters.tol = tol;
parameters.MaxFevals = MaxFevals;
parameters.R0=3;

%Anderson parameters
parameters.M = M;
parameters.Droptol = Droptol;

%Model parameters
parameters.beta=0.3;
parameters.gamma=0.1;
parameters.a1 = 1000;
parameters.a2 = 0.1;

%Adapted FBSM inputs
SecantTol = 1e-6;
s =45;

parameters.theta1 = 0.63;
theta1 = parameters.theta1;
parameters.theta2  =0;
theta2 = parameters.theta2;

%Other set-up

CumulativeFevals = 0;

%Generate first secant method value
[z1,Fevals] = Sweeps_Anderson(theta1,parameters);
CumulativeFevals = CumulativeFevals + Fevals;
Va = z1(end,5)-s;

%Generate second secant method value
[z2,Fevals] = Sweeps_Anderson(theta2,parameters);
CumulativeFevals = CumulativeFevals + Fevals;
Vb = z2(end,5)-s;

%Perform Secant method
SecantErr = inf;

while SecantErr > SecantTol

    if (abs(Va) > abs(Vb))
        temp1 = theta1;
        theta1 = theta2;
        theta2 = temp1;
        temp2 = Va;
        Va = Vb;
        Vb = temp2;
    end

    d = Va*(theta2-theta1)/(Vb-Va);

    %Updating stored values
    theta2 = theta1;
    Vb = Va;
    theta1 = theta1-d;

    [z,Fevals] = Sweeps_Anderson(theta1,parameters);
    Va = z(end,5) - s;
    SecantErr = abs(Va);
    CumulativeFevals = CumulativeFevals + Fevals;

end

Sol=z;
Fevals = CumulativeFevals;

subplot(2,2,1)
hold on;
plot(z(:,1),z(:,2));
grid on;

subplot(2,2,2)
hold on;
plot(z(:,1),z(:,3),'-','LineWidth',1);
grid on;

subplot(2,2,3)
hold on;
plot(z(:,1),z(:,5),'-','LineWidth',1);
grid on;

subplot(2,2,4)
hold on
plot(z(:,1), z(:,6), 'LineWidth', 1);
grid on;

end