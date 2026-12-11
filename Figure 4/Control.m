  
function f = Control(y,Lambda,parameters)

a2=parameters.a2;
temp=(Lambda(:,2)-Lambda(:,3)-Lambda(:,4)).*y(:,2)/(2*a2);
f=max(0,min(temp,0.05));