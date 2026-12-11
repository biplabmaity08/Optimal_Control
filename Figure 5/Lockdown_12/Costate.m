function f = Costate(Lambda,y,U,parameters)
%% Extract Model Parameters
beta = parameters.beta;
gamma = parameters.gamma; 
a1 = parameters.a1; 
 %% Adjoint Differential Equations
f=[-a1*beta*(1-U)*y(2)+Lambda(1)*beta*(1-U)*y(2)-Lambda(2)*beta*(1-U)*y(2),-a1*beta*(1-U)*y(1)+Lambda(1)*beta*(1-U)*y(1)-Lambda(2)*beta*(1-U)*y(1)+Lambda(2)*gamma-Lambda(3)*gamma,0,0];