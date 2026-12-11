  
function f = Costate(i,Lambda,y,V,parameters)

beta = parameters.beta;
gamma = parameters.gamma; 
c = parameters.c; 
I_max=parameters.I_max;
u=parameters.u;
f=[(Lambda(1)-Lambda(2))*beta*(1-u(i))*y(2),-c*((1+exp(-100*(y(2)+y(3)-I_max)))+100*((y(2)+y(3)-I_max)*exp(-100*(y(2)+y(3)-I_max))))/((1+exp(-100*(y(2)+y(3)-I_max)))^2)+Lambda(1)*beta*(1-u(i))*y(1)-Lambda(2)*(beta*(1-u(i))*y(1)-gamma-V)-Lambda(3)*V-Lambda(4)*V,-c*((1+exp(-100*(y(2)+y(3)-I_max)))+100*((y(2)+y(3)-I_max)*exp(-100*(y(2)+y(3)-I_max))))/((1+exp(-100*(y(2)+y(3)-I_max)))^2)+Lambda(3)*gamma,0];
