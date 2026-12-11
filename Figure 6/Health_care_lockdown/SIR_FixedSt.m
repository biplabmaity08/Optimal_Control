%%SIR_FixedSt(1e-6,1000, 5, 1e6);
%SIR_FixedSt(1e-6, 1000, 5, 1e6);umax=0.6
function [Sol,Fevals] = SIR_FixedSt(tol,MaxFevals,M,Droptol)
% weight C_3=1/c.
%H_max=I_max
parameters.Tfinal=400;
Tfinal = parameters.Tfinal; 
parameters.dt = 0.1; 
parameters.N = Tfinal/parameters.dt+1; 
parameters.omega = 0.5; 
parameters.tol = tol;
parameters.MaxFevals = MaxFevals;
parameters.I_max=0.141;
parameters.M = M;
parameters.Droptol = Droptol;
SecantTol = 1e-6;



parameters.beta=0.3;
parameters.gamma=0.1;
parameters.c =20;  
s =12;
parameters.theta1 = 0;
theta1 = parameters.theta1; 
parameters.theta2  =0.25;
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



figure
subplot(2,2,1)%susceptable
plot(z(:,1),z(:,2),'-','LineWidth',1);

subplot(2,2,2)%Infection
plot(z(:,1),z(:,3),'-','LineWidth',1);

subplot(2,2,3)%cumulative resource

plot(z(:,1),z(:,5),'-','LineWidth',1);

subplot(2,2,4) %lockdown 
 
plot(z(:,1), z(:,6), '-', 'LineWidth', 1); 


