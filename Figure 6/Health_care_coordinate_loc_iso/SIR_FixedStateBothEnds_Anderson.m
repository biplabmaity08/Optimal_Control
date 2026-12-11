%%SIR_FixedStateBothEnds_Anderson(1e-6, 250, 5, 1e6,u);
function [Sol,Fevals] = SIR_FixedStateBothEnds_Anderson(tol,MaxFevals,M,Droptol,u)
% H_max = I_max: Maximum allowable infected population threshold
% C_4 = 1/c: Weighting coefficient associated with the control cost

parameters.Tfinal = 400; 
Tfinal = parameters.Tfinal; 
parameters.dt = 0.1; 
parameters.N = Tfinal/parameters.dt+1; 
parameters.omega = 0.55; 
parameters.tol = tol;
parameters.MaxFevals = MaxFevals;
parameters.I_max=0.1;
parameters.M = M;
parameters.Droptol = Droptol;

parameters.beta=0.3;
parameters.gamma=0.1;
parameters.c =0.1;
 parameters.u=u;


SecantTol = 1e-6; 
s =0.2; 
parameters.theta1 = -10;
theta1 = parameters.theta1; 
parameters.theta2  =10;
theta2 = parameters.theta2; 

CumulativeFevals = 0;

[z1,Fevals]  = Sweeps_Anderson(theta1,parameters); 
CumulativeFevals = CumulativeFevals + Fevals; 
Va = z1(end,5)-s;
 

[z2,Fevals] = Sweeps_Anderson(theta2,parameters);
CumulativeFevals = CumulativeFevals + Fevals;
Vb = z2(end,5)-s;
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

figure;
subplot(2,2,1)
plot(z(:,1),z(:,2),'-','LineWidth',1);%S

subplot(2,2,2)
plot(z(:,1),z(:,4)+z(:,3),'-','LineWidth',1);%I+Q

subplot(2,2,3)%w
yyaxis right
plot(z(:,1),z(:,5)*100,'-','LineWidth',1);

subplot(2,2,4)  %v
yyaxis right
plot(z(:,1), z(:,6), '-', 'LineWidth', 1);  

