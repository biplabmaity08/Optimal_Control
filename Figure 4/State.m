 
function f = State(y,U,parameters)

beta = parameters.beta; 
gamma = parameters.gamma; 

f=[-beta*y(1)*y(2),beta*y(1)*y(2)-gamma*y(2)-U*y(2),U*y(2)-gamma*y(3),U*y(2)];
