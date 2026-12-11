function f = State(y,U,parameters)

beta = parameters.beta; 
gamma = parameters.gamma; 

f=[-beta*(1-U)*y(1)*y(2),beta*(1-U)*y(1)*y(2)-gamma*y(2),gamma*y(2),U];
