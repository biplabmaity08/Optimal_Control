  
function f = Control(y,Lambda,parameters)

a1 = parameters.a1;
a2 = parameters.a2;
beta=parameters.beta;
temp=((Lambda(:,2)-Lambda(:,1)).*beta.*y(:,1).*y(:,2)+a1.*beta.*y(:,1).*y(:,2)-Lambda(:,4))/(2*a2);
f=max(0,min(temp,0.25));
