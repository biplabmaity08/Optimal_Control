%%>SIR_FixedStateBothEnds_Anderson(1e-6,250,5, 1e6,u);

function [Sol,Fevals] = SIR_FixedStateBothEnds_Anderson(tol,MaxFevals,M,Droptol,u)

% change v_max in presence of lockdown 
parameters.Tfinal = 400;
Tfinal = parameters.Tfinal;
parameters.dt = 0.1;
parameters.N = Tfinal/parameters.dt+1;
parameters.omega = 0.9;
parameters.tol = tol;
parameters.MaxFevals = MaxFevals;
parameters.u = u;

parameters.M = M;
parameters.Droptol = Droptol;

%Model parameters
parameters.beta = 0.3;
parameters.gamma = 0.1;
parameters.c1 = 5;
parameters.c2 = 1;

%Adapted FBSM inputs
SecantTol = 1e-6;
s = 0.2;

parameters.theta1 = 0;
theta1 = parameters.theta1;
parameters.theta2 = 1;
theta2 = parameters.theta2;

CumulativeFevals = 0;

[z1,Fevals] = Sweeps_Anderson(theta1,parameters);
CumulativeFevals = CumulativeFevals + Fevals;
Va = z1(end,5)-s;

[z2,Fevals] = Sweeps_Anderson(theta2,parameters);
CumulativeFevals = CumulativeFevals + Fevals;
Vb = z2(end,5)-s;

%Perform Secant method
SecantErr = inf;

while SecantErr > SecantTol

    if abs(Va) > abs(Vb)
        temp1 = theta1;
        theta1 = theta2;
        theta2 = temp1;

        temp2 = Va;
        Va = Vb;
        Vb = temp2;
    end

    d = Va*(theta2-theta1)/(Vb-Va);

    theta2 = theta1;
    Vb = Va;
    theta1 = theta1-d;

    [z,Fevals] = Sweeps_Anderson(theta1,parameters);
    Va = z(end,5)-s;
    SecantErr = abs(Va);
    CumulativeFevals = CumulativeFevals + Fevals;

end

Sol = z;
Fevals = CumulativeFevals;
subplot(2,2,1)
plot(z(:,1),z(:,2),'LineWidth',1)
subplot(2,2,2)
hold on
plot(z(:,1),z(:,3)+z(:,4),'-','LineWidth',1);
hold on
yyaxis right
plot(z(:,1),z(:,4),'LineStyle',':','LineWidth',1);

subplot(2,2,3)
hold on
yyaxis right
plot(z(:,1),z(:,5)*100,'-','LineWidth',1);

subplot(2,2,4)
hold on
yyaxis right
plot(z(:,1),z(:,6),'-','LineWidth',1);
