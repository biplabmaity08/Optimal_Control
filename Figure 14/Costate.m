  
function f = Costate(i,Lambda,y,V,parameters)

beta = parameters.beta;
gamma = parameters.gamma; 
c1 = parameters.c1; 
u=parameters.u;
alpha=parameters.alpha;

f=[-c1*beta*(1-u(i))*(y(2)+alpha*y(3))+Lambda(1)*beta*(1-u(i))*(y(2)+alpha*y(3))-Lambda(2)*beta*(1-u(i))*y(2)-Lambda(2)*beta*(1-u(i))*(y(2)+alpha*y(3)),...
    -c1*beta*(1-u(i))*y(1)+Lambda(1)*beta*(1-u(i))*y(1)-Lambda(2)*beta*(1-u(i))*y(1)+Lambda(2)*V+Lambda(2)*gamma-Lambda(3)*V-Lambda(4)*V,...
   -c1*beta*(1-u(i))*alpha*y(1)+Lambda(1)*beta*(1-u(i))*alpha*y(1)-Lambda(2)*beta*(1-u(i))*alpha*y(1)+gamma*Lambda(3),...
    0];