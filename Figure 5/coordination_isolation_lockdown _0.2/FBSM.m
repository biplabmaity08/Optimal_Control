  
function [y,Lambda,Uupdate] = FBSM(y,U,parameters)
dt = parameters.dt;
N = parameters.N;
theta=parameters.theta;

i = 0; % Initialize the forward-sweep loop counter
%% Forward Sweep: Fourth-Order Runge-Kutta Method
while i < N-1
    i=i+1;
    % Compute the four Runge-Kutta coefficients
    k1 = State(i,y(i,:),U(i),parameters);
    k2 = State(i,y(i,:)+dt*k1/2,0.5*(U(i)+U(i+1)),parameters);
    k3 = State(i,y(i,:)+dt*k2/2,0.5*(U(i)+U(i+1)),parameters);
    k4 = State(i,y(i,:)+dt*k3,U(i+1),parameters);
    % Update the state variables using the RK4 scheme
    y(i+1,:) = y(i,:) + (dt/6)*(k1+2*k2+2*k3+k4);
end

Lambda = zeros(length(y),4); %Initialise Lambda
Lambda(end,:) = [0;0;0;theta];%Apply transversality conditions to obtain final time condition on Lambda (costate)
i = 0; %Initialise loop variable
j = N; %Initialise loop variable

%% Backward Sweep: Fourth-Order Runge-Kutta Method
while j > 1 
    i = i+1;
    j = N-i;
     % Compute the four Runge-Kutta coefficients for the adjoint system
    k1 = Costate(i,Lambda(j+1,:),y(j+1,:),U(j+1),parameters);
    k2 = Costate(i,Lambda(j+1,:)-dt*k1/2,0.5*(y(j,:)+y(j+1,:)),0.5*(U(j)+U(j+1)),parameters);
    k3 = Costate(i,Lambda(j+1,:)-dt*k2/2,0.5*(y(j,:)+y(j+1,:)),0.5*(U(j)+U(j+1)),parameters);
    k4 = Costate(i,Lambda(j+1,:)-dt*k3,y(j,:),U(j),parameters);
    % Update the adjoint variables using the backward RK4 scheme
    Lambda(j,:) = Lambda(j+1,:) - (dt/6)*(k1+2*k2+2*k3+k4);
end
%% Optimal Control Update
% Calculate the updated control using the state and adjoint solutions
Uupdate = Control(y,Lambda,parameters);


