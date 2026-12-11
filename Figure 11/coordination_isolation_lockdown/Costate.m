  
function f = Costate(i,Lambda,y,V,parameters)

beta = parameters.beta;
gamma = parameters.gamma; 
c1 = parameters.c1; 
 u=parameters.u;
f=[(Lambda(1)-Lambda(2)-c1)*beta*(1-u(i))*y(2),(Lambda(1)-Lambda(2)-c1)*beta*(1-u(i))*y(1)+Lambda(2)*(gamma+V)-Lambda(3)*(V)-Lambda(4)*V,gamma*Lambda(3),0];
