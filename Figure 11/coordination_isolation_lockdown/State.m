 
function f = State(i,y,V,parameters)

beta = parameters.beta; 
gamma = parameters.gamma; 
u=parameters.u;
f=[-beta*(1-u(i))*y(1)*y(2),beta*(1-u(i))*y(1)*y(2)-gamma*y(2)-V*y(2),V*y(2)-gamma*y(3),V*y(2)];
