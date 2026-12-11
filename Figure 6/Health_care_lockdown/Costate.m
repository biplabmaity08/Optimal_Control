  
function f = Costate(Lambda,y,U,parameters)

beta = parameters.beta;
gamma = parameters.gamma; 
c = parameters.c; 
I_max=parameters.I_max;

f=[(Lambda(1)-Lambda(2))*beta*(1-U)*y(2),-c*((1+exp(-100*(y(2)-I_max)))+100*((y(2)-I_max)*exp(-100*(y(2)-I_max))))/((1+exp(-100*(y(2)-I_max)))^2)+(Lambda(1)-Lambda(2))*beta*(1-U)*y(1)+(Lambda(2)-Lambda(3))*gamma,0,0];
