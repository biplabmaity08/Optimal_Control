  
function f = Control(y,Lambda,parameters)


temp=((Lambda(:,2)-Lambda(:,3)- Lambda(:,4)).*y(:,2))/(2);
f=max(0,min(temp,0.05));



