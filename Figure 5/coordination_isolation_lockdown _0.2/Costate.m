  
function f = Costate(i,Lambda,y,V,parameters)
%% Extract Model Parameters
beta = parameters.beta;
gamma = parameters.gamma; 
a1 = parameters.a1; 
 u=parameters.u;% Extract lockdown control
 %% Adjoint Differential Equations
f=[(Lambda(1)-Lambda(2)-a1)*beta*(1-u(i))*y(2),(Lambda(1)-Lambda(2)-a1)*beta*(1-u(i))*y(1)+Lambda(2)*(gamma+V)-Lambda(3)*(V)-Lambda(4)*V,gamma*Lambda(3),0];
