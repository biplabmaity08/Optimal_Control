function [z,SweepFevals] = Sweeps_Anderson(theta,parameters)

%% Set-up
parameters.theta = theta;
tol=parameters.tol;
MaxFevals = parameters.MaxFevals;
N = parameters.N;
omega = parameters.omega;
Tfinal = parameters.Tfinal;
t_y = linspace(0,Tfinal,N);

%Anderson parameters
M = parameters.M;
Droptol = parameters.Droptol;

%AML model initial conditions
S(1) = 0.99999;
I(1) = 0.00001;
R(1) = 0;
Z(1)=0;
y0 = [S(1),I(1),R(1),Z(1)];
X0 = zeros(N,1);

SweepFevals = 0;
Err = inf;

%% Perform Anderson method
%Generate initial control updates for Anderson method
[~,~,X1] = FBSM(y0,X0,parameters);
X1 = omega*X0 + (1-omega)*X1;
[~,~,X2] = FBSM(y0,X1,parameters);
X2 = omega*X1 + (1-omega)*X2;
SweepFevals = SweepFevals+2;

%Form matrix to store control guesses
X = [X0,X1];

%Compute initial residuals
g0 = X1-X0;
g1 = X2-X1;

%Form matrices
G = [g0,g1];
dX = X1-X0;

%Form initial residual difference
dG = g1-g0;

m = 1;

while Err > tol

    gamma = lsqminnorm(dG,G(:,end));

    if m < M
        X = [X, X(:,end)+G(:,end)-(dX+dG)*gamma];
        dX = [dX, X(:,end)-X(:,end-1)];
        [y,Lambda,Xn] = FBSM(y0,X(:,end),parameters);
        Xn = omega*X(:,end) + (1-omega)*Xn;
        G = [G, Xn-X(:,end)];
        SweepFevals = SweepFevals+1;
        dG = [dG, G(:,end)-G(:,end-1)];
        m = m+1;

    else
        Xn = X(:,end)+G(:,end)-(dX+dG)*gamma;
        X = [X, Xn];
        [y,Lambda,Xn] = FBSM(y0,X(:,end),parameters);
        SweepFevals = SweepFevals +1;
        Xn = omega*X(:,end) + (1-omega)*Xn;

        %Erase oldest stored values and include newest computed values.
        G(:,1:end-1) = G(:,2:end);
        G(:,end) = Xn-X(:,end);
        dX(:,1:end-1) = dX(:,2:end);
        dX(:,end) = X(:,end)-X(:,end-1);
        dG(:,1:end-1) = dG(:,2:end);
        dG(:,end) = G(:,end)-G(:,end-1);
    end

    ConddG = cond(dG);

    %If matrix is poorly conditioned, remove oldest columns
    while m > 1 && ConddG>Droptol
        dG = dG(:,2:end);
        dX = dX(:,2:end);
        m = m - 1;
        fprintf('cond(D) = %e, reducing mAA to %d \n', ConddG, m);
        ConddG = cond(dG);
    end

    Err = norm(G(:,end));

    if SweepFevals > MaxFevals
        error('Maximum function evaluations of %i reached, current error of %e does not meet required tolerance of %e',MaxFevals,Err,tol)
    end
end

z = [t_y',y,Xn,Lambda];

end