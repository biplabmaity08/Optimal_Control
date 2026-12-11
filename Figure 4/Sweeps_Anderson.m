

function [z,SweepFevals] = Sweeps_Anderson(theta,parameters)
% Performs the Anderson-accelerated Forward-Backward Sweep Method (FBSM)
% for a prescribed terminal adjoint guess theta and given model parameters.
%% Output:
% z           : Numerical solution containing time, state variables,
%               optimal control, and adjoint variables.
% SweepFevals : Total number of FBSM evaluations performed.

%% Initialization and Numerical Set-up
parameters.theta = theta; %Prescribed terminal adjoint guess
tol=parameters.tol; %Convergence tolerance
MaxFevals = parameters.MaxFevals; %Maximum allowable FBSM evaluations
N = parameters.N; %Number of time discretisation nodes
omega = parameters.omega; %Relaxation parameter
Tfinal = parameters.Tfinal; %Final simulation time
t_y = linspace(0,Tfinal,N); %Time discretisation for plotting

%% Anderson Acceleration Parameters
M = parameters.M; %Maximum Anderson memory depth
Droptol = parameters.Droptol; %Maximum allowable condition number

%% Initial Conditions
% AML model initial conditions
S(1) = 0.99999; %Initial susceptible population
I(1) = 0.00001; %Initial infected population
Q(1) = 0; %Initial isolated population
Z(1) = 0; %Initial cumulative resource
y0 = [S(1),I(1),Q(1),Z(1)]; %Initial state vector
X0 = zeros(N,1); %Initial guess for the control

SweepFevals = 0; %Initialize FBSM evaluation counter
Err = inf; %Initialize convergence error

%% Anderson-Accelerated Forward-Backward Sweep Iteration
% Generate the first two relaxed control iterates

[~,~,X1] = FBSM(y0,X0,parameters);
X1 = omega*X0 + (1-omega)*X1; %Apply relaxation factor to aid convergence

[~,~,X2] = FBSM(y0,X1,parameters);
X2 = omega*X1 + (1-omega)*X2; %Apply relaxation factor to aid convergence

SweepFevals = SweepFevals+2;

%% Initialize Anderson Difference Matrices
% Store the initial control iterates
X = [X0,X1]; %Only X0 and X1 are stored; X2 is used to construct
             %the initial residual difference matrix

% Calculate the initial residual vectors
g0 = X1-X0;
g1 = X2-X1;

G = [g0,g1]; %Matrix containing the control residual vectors
dX = X1-X0; %Initial control difference
dG = g1-g0; %Initial residual difference

m = 1; %Current number of stored difference columns

%% Anderson Acceleration Loop
while Err > tol

    % Solve the least-squares problem to obtain Anderson coefficients
    gamma = lsqminnorm(dG,G(:,end));

    if m < M
        % Compute and store the Anderson-accelerated control update
        X = [X,X(:,end)+G(:,end)-(dX+dG)*gamma];

        % Update the control difference matrix
        dX = [dX,X(:,end)-X(:,end-1)];

        % Perform the forward-backward sweep with the updated control
        [y,Lambda,Xn] = FBSM(y0,X(:,end),parameters);

        % Apply relaxation to the updated control
        Xn = omega*X(:,end) + (1-omega)*Xn;

        % Update the residual matrix
        G = [G,Xn-X(:,end)];
        SweepFevals = SweepFevals+1;

        % Update the residual difference matrix
        dG = [dG,G(:,end)-G(:,end-1)];

        m = m+1;

    else
        % Compute the Anderson-accelerated control update
        Xn = X(:,end)+G(:,end)-(dX+dG)*gamma;
        X = [X,Xn];

        % Perform the forward-backward sweep with the updated control
        [y,Lambda,Xn] = FBSM(y0,X(:,end),parameters);
        SweepFevals = SweepFevals+1;

        % Apply relaxation to the updated control
        Xn = omega*X(:,end) + (1-omega)*Xn;

        % Remove the oldest stored information and incorporate
        % the newly computed control residuals and differences
        G(:,1:end-1) = G(:,2:end);
        G(:,end) = Xn-X(:,end);

        dX(:,1:end-1) = dX(:,2:end);
        dX(:,end) = X(:,end)-X(:,end-1);

        dG(:,1:end-1) = dG(:,2:end);
        dG(:,end) = G(:,end)-G(:,end-1);
    end

    %% Condition Number Monitoring
    % Evaluate the condition number of the residual difference matrix
    ConddG = cond(dG);

    % Reduce the Anderson memory depth if the matrix is poorly conditioned
    while m > 1 && ConddG > Droptol
        dG = dG(:,2:end);
        dX = dX(:,2:end);
        m = m-1;

        fprintf('cond(D) = %e, reducing mAA to %d \n',ConddG,m);

        ConddG = cond(dG);
    end

    %% Convergence Assessment
    % Compute the infinity norm of the latest control residual
    Err = norm(G(:,end),inf);

    % Terminate the algorithm if the maximum evaluation limit is exceeded
    if SweepFevals > MaxFevals
        error('Maximum function evaluations of %i reached, current error of %e does not meet required tolerance of %e',MaxFevals,Err,tol)
    end
end

%% Return the Numerical Solution
% Assemble time, state variables, control, and adjoint variables
z = [t_y',y,Xn,Lambda]; %Return time discretisation, state, control and co-state.
