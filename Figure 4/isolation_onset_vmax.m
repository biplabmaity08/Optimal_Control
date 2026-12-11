
%%%%%% early isolation(purple colour) %%%%%%%%%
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



% %% Late isolation (green colour) 
% 
% parameters.beta  = 0.3;
% parameters.gamma = 0.1;
% parameters.vmax  = 0.05;
% parameters.Tfinal = 400;
% parameters.dt = 0.1;
% tspan = 0:parameters.dt:parameters.Tfinal; 
% 
% %% Control u(t)
% u = zeros(length(tspan),1);   
% % Replace by your optimal control if available
% 
% 
% %% Initial conditions
% S0 = 0.99999;
% I0 = 0.00001;
% Q0 = 0;
% w0 = 0; 
% Y0 = [S0 I0 Q0 w0];
% 
% %% Solve system
% opts = odeset('RelTol',1e-10,'AbsTol',1e-10);
% [t,y] = ode45(@(t,y) model(t,y,u,parameters,tspan), ...
%                tspan,Y0,opts);
%  %% Extract variables
% S = y(:,1);
% I = y(:,2);
% Q = y(:,3);
% w = y(:,4);
%  
% v = zeros(length(t),1);
% for k = 1:length(t)
% 
%     if t(k) <56.4 % control starting time 
%         v(k) = 0;
%     else
%         if w(k) <= 0.2
%             v(k) = parameters.vmax;
%         else
%             v(k) = 0;
%         end
%     end
% 
% end
% 
% % Green colour
% green = [0.20 0.55 0.30];
% 
% figure;
% 
% subplot(2,2,1)
% hold on;
% plot(t,S,'Color',green,'LineWidth',2);
% grid on;
% box on;
% 
% subplot(2,2,2)
% hold on;
% yyaxis right
% ylim([0,0.3]);
% 
% plot(t,Q,'Color',green,'LineWidth',2);
% plot(t,I+Q,'Color',green,'LineWidth',2);
% grid on;
% box on;
% 
% subplot(2,2,3)
% hold on;
% plot(t,w*100,'Color',green,'LineWidth',2);
% grid on;
% box on;
% 
% subplot(2,2,4)
% hold on;
% plot(t,v,'Color',green,'LineWidth',2);
% grid on;
% box on;
% 
% % model function
%  
% function dydt = model(t,y,u,parameters,time)
% 
% S = y(1);
% I = y(2);
% Q = y(3);
% w = y(4);
% 
% beta  = parameters.beta;
% gamma = parameters.gamma;
% vmax  = parameters.vmax;
% 
% dt = parameters.dt;
% 
% %% Control interpolation
% k = floor(t/dt)+1;
% k = min(k,length(u));
% 
% ut = u(k);
% 
% if t < 56.4
%     vt = 0;
% else
%     if w <= 0.2
%         vt = vmax;
%     else
%         vt = 0;
%     end
% end
% 
% %% Model equations
% dS = -beta*(1-ut)*S*I;
% 
% dI = beta*(1-ut)*S*I ...
%      - (gamma + vt)*I;
% 
% dQ = vt*I ...
%      - gamma*Q;
% 
% %% Resource depletion
% dw = vt*I;
% 
% dydt = [dS;
%         dI;
%         dQ;
%         dw];
% 
% end
