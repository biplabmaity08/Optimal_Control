 
function f = Control(y,Lambda,parameters)

c3=parameters.c3;
temp=(Lambda(:,2)-Lambda(:,3)-Lambda(:,4)).*y(:,2)/(2*c3);

f=max(0,min(temp,0.05));
