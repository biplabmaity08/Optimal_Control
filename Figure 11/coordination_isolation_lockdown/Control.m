 
function f = Control(y,Lambda,parameters)

c2=parameters.c2;
temp=(Lambda(:,2)-Lambda(:,3)-Lambda(:,4)).*y(:,2)/(2*c2);

f=max(0,min(temp,0.051));%0.044
