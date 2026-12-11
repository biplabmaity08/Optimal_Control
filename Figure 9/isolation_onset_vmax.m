
% Change v_max to 0.04, 0.05, and 0.06.
parameters.beta  = 0.3;
parameters.gamma = 0.1;
parameters.vmax  = 0.05;

parameters.Tfinal = 400;
parameters.dt = 0.1;

tspan = 0:parameters.dt:parameters.Tfinal;


u = zeros(length(tspan),1);% lockdown control
%Initial conditions
S0 = 0.99999;
I0 = 0.00001;
Q0 = 0;
w0 = 0;

Y0 = [S0 I0 Q0 w0];

%Solve
opts = odeset('RelTol',1e-10,'AbsTol',1e-10);
[t,y] = ode45(@(t,y) model(t,y,u,parameters,tspan),tspan,Y0,opts);

S = y(:,1);
I = y(:,2);
Q = y(:,3);
w = y(:,4);

%Compute switching vaccination v(t)
v = zeros(length(t),1);
disp(length(t));
for k = 1:length(t)
    if w(k) <= 0.2
        v(k) = parameters.vmax;
    else
        v(k) = 0;
    end
end

%Subplots
figure;

purple = [0.4940 0.1840 0.5560];

subplot(2,2,1)
plot(t,S,'Color',purple,'LineWidth',2)
grid on

subplot(2,2,2)
hold on;
plot(t,I+Q,'Color',purple,'LineStyle','-','LineWidth',2)
yyaxis right
plot(t,Q,'Color',purple,'LineStyle',':','LineWidth',2)
grid on

subplot(2,2,3)
plot(t,w*100,'Color',purple,'LineWidth',2)
grid on

subplot(2,2,4)
plot(t,v,'Color',purple,'LineWidth',2)
grid on

function dydt = model(t,y,u,parameters,time)

S = y(1);
I = y(2);
Q = y(3);
w = y(4);

beta  = parameters.beta;
gamma = parameters.gamma;
vmax  = parameters.vmax;

dt = parameters.dt;

k = floor(t/dt)+1;
ut = u(k);

%Switching control
if w <= 0.2
    vt = vmax;
else
    vt = 0;
end

%System equations
dS = -beta*(1-ut)*I*S;
dI = beta*(1-ut)*I*S - (gamma + vt)*I;
dQ = vt*I - gamma*Q;
dw = I*vt;

dydt = [dS; dI; dQ; dw];

end

