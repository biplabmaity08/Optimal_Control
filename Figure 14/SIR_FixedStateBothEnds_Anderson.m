
 
%%> SIR_FixedStateBothEnds_Anderson(1e-6, 250, 5, 1e6,u);
function [Sol,Fevals] = SIR_FixedStateBothEnds_Anderson(tol,MaxFevals,M,Droptol,u)
% Weight parameter C_2 = c_3/c_1
% Isolation effectiveness alpha = epsilon; consider 60% and 80%.
parameters.Tfinal = 400;
Tfinal = parameters.Tfinal;
parameters.dt = 0.1;
parameters.N = Tfinal/parameters.dt+1;
parameters.omega = 0.1;
parameters.tol = tol;
parameters.MaxFevals = MaxFevals;
parameters.u = u;

parameters.M = M;
parameters.Droptol = Droptol;
parameters.alpha = 0.4;%(60%)

parameters.beta = 0.3;
parameters.gamma = 0.1;
parameters.c1 = 5;
parameters.c3 = 1;

SecantTol = 1e-6;
s = 0.2;

parameters.theta1 = 1;
theta1 = parameters.theta1;
parameters.theta2 = 0;
theta2 = parameters.theta2;

CumulativeFevals = 0;

[z1,Fevals] = Sweeps_Anderson(theta1,parameters);
CumulativeFevals = CumulativeFevals + Fevals;
Va = z1(end,5)-s;

[z2,Fevals] = Sweeps_Anderson(theta2,parameters);
CumulativeFevals = CumulativeFevals + Fevals;
Vb = z2(end,5)-s;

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
hold on
plot(z(:,1),z(:,2),'-','LineWidth',1);

subplot(2,2,2)
hold on
plot(z(:,1),z(:,3),'-','LineWidth',1);

subplot(2,2,3)
yyaxis right
hold on
plot(z(:,1),z(:,5),'-','LineWidth',1);

subplot(2,2,4)
yyaxis right
hold on
plot(z(:,1),z(:,6),'-','LineWidth',1);
