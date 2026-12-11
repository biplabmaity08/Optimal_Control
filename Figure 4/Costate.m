  
function f = Costate(Lambda,y,U,parameters)
%% Extract Model Parameters
beta = parameters.beta;
gamma = parameters.gamma; 
a1 = parameters.a1; 
 %% Adjoint Differential Equations
f=[-a1*beta*y(2)+Lambda(1)*beta*y(2)-Lambda(2)*beta*y(2),-a1*beta*y(1)+Lambda(1)*beta*y(1)-Lambda(2)*beta*y(1)+Lambda(2)*U+Lambda(2)*gamma-Lambda(3)*gamma-Lambda(3)*U-Lambda(4)*U,Lambda(3)*gamma,0];