function [y,Lambda,Uupdate] = FBSM(y,U,parameters)

dt = parameters.dt;
N = parameters.N;
theta = parameters.theta;

i = 0;

while i < N-1
    i = i+1;

    k1 = State(i,y(i,:),U(i),parameters);
    k2 = State(i,y(i,:)+dt*k1/2,0.5*(U(i)+U(i+1)),parameters);
    k3 = State(i,y(i,:)+dt*k2/2,0.5*(U(i)+U(i+1)),parameters);
    k4 = State(i,y(i,:)+dt*k3,U(i+1),parameters);

    y(i+1,:) = y(i,:) + (dt/6)*(k1+2*k2+2*k3+k4);
end

Lambda = zeros(length(y),4);
Lambda(end,:) = [0;0;0;theta];

i = 0;
j = N;

while j > 1
    i = i+1;
    j = N-i;

    k1 = Costate(i,Lambda(j+1,:),y(j+1,:),U(j+1),parameters);
    k2 = Costate(i,Lambda(j+1,:)-dt*k1/2,0.5*(y(j,:)+y(j+1,:)),0.5*(U(j)+U(j+1)),parameters);
    k3 = Costate(i,Lambda(j+1,:)-dt*k2/2,0.5*(y(j,:)+y(j+1,:)),0.5*(U(j)+U(j+1)),parameters);
    k4 = Costate(i,Lambda(j+1,:)-dt*k3,y(j,:),U(j),parameters);

    Lambda(j,:) = Lambda(j+1,:) - (dt/6)*(k1+2*k2+2*k3+k4);
end

Uupdate = Control(y,Lambda,parameters);

end