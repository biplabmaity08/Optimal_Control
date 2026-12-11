  
function f = Control(y,Lambda,parameters)



beta=parameters.beta;
temp=((Lambda(:,2)-Lambda(:,1)).*beta.*y(:,1).*y(:,2)-Lambda(:,4))/(2);
f=max(0,min(temp,0.6));
