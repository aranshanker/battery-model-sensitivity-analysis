
clear
clc
close all % close all figures

load('NEDC_75SoC_25degC.mat');    % Load a current/voltage profile that was measured at 75% SoC 25degC
load('PanNCRBD_3Ah_OCVmean.mat'); % Load the Panasonic OCV data

currVec = -data.Current;           % Extract the current profile, negative is discharge

timeVec = data.TotalTime - data.TotalTime(1);               % Extract the time profile
SoC0 = 0.75;                                                % Specify inital SoC
order = 1;                                                  % A first order ECM

% Set up parameters for sampling 
M = 100; % Number of points sampled
N=numel(currVec);
mean_Ro = 43E-3; % internal resistance
var_Ro = 43E-4;
mean_Rp = 35.7E-3; % polarisation resistance
var_Rp = 35.7E-4;
mean_tau = 63; % time constant 
var_tau = 6.3;

% Assign Parameter distributions
ro=lhsnorm(mean_Ro,sqrt(var_Ro),M);
rp=lhsnorm(mean_Rp,sqrt(var_Rp),M);
tau=lhsnorm(mean_tau,sqrt(var_tau),M);
% Random normal distributions
%ro = mean_Ro+sqrt(var_Ro)*randn(M,1);
%rp = mean_Rp+sqrt(var_Rp)*randn(M,1);
%tau = mean_tau+sqrt(var_tau)*randn(M,1);
theta=[ro,rp,tau];

% Plot parameter distributions
figure('Name','Distribution of ro')
histogram(ro,20) % could relate no. of bins to M
title('Distribution of Parameter ro')
xlabel('Value of Parameter ro')
ylabel('Number of Sample Points')

figure('Name','Distribution of rp')
histogram(rp,20) % could relate no. of bins to M
title('Distribution of Parameter rp')
xlabel('Value of Parameter rp')
ylabel('Number of Sample Points')

figure('Name','Distribution of tau')
histogram(tau,20) % could relate no. of bins to M
title('Distribution of Parameter tau')
xlabel('Value of Parameter tau')
ylabel('Number of Sample Points')

% Plot simulated voltage
figure('Name','Simulated Voltage Plot')
plot(timeVec/3600,data.Voltage,'. -')
xlabel('Time (Hours)')
ylabel('Voltage (V)')

%% Uncertainty Analysis

% Plotting the ouput curves for each set of parameter samples
figure('Name','Test Model Output for Various Parameter Samples')

for i=1:M
    % Propagating the uncertainty in all parameters through the model
    volVec(:,i) = EquivalentCircuitModel(theta(i,:), currVec, timeVec, refSoC, meanOCV, SoC0, order, normCap);
    plot(timeVec/3600,volVec(:,i))
    hold on 
end
title('ECM Output for Various Parameter Samples')
xlabel('Time (Hours)')
ylabel('Voltage (V)')
hold off

% Calculating total uncertainty in the model output
var_tot=var(volVec');
var_tot_avg=mean(var_tot);

%% First order sensitivity for parameter r0

% Fixing each outer loop at one sample of parameter ro
for i=1:M
    % Creating the appropriate matrix of parameter values 
    theta_ro1=[repmat(ro(i),M,1),rp,tau];
    for j=1:M
        % Generating the matrix of output values for each parameter sample
        % in the matrix of parameter values
        volVec(:,j) = EquivalentCircuitModel(theta_ro1(j,:), currVec, timeVec, refSoC, meanOCV, SoC0, order, normCap);
    end
    for k=1:N
        % Taking the mean of each row of the resulting matrix of output values and assigning
        % this vector as a column 
        expect_ro1(i,k)=mean(volVec(k,:));
    end
end

% Breaking down the matrix into a row vector and then into a single value
% sensitvity index
var_ro1=var(expect_ro1);
var_ro1_avg=mean(var_ro1);
si_ro=var_ro1_avg/var_tot_avg;

%% Total order sensitvity of parameter ro

% Fixing each outer loop at one sample of all parameters except ro
for i=1:M
    % Creating the appropriate matrix of parameter values 
    theta_rotot=[ro,repmat(rp(i),M,1),repmat(tau(i),M,1)];
    for j=1:M
        % Generating the matrix of output values
        volVec(:,j) = EquivalentCircuitModel(theta_rotot(j,:), currVec, timeVec, refSoC, meanOCV, SoC0, order, normCap);
    end
    for k=1:N
        % Taking the variance of each row of the resulting matrix
        var_rotot(i,k)=var(volVec(k,:));
    end 
end
     
% Breaking down the matrix into a row vector and then into a single value
% sensitvity index
expect_rotot=mean(var_rotot);
expect_rotot_avg=mean(expect_rotot);
sTi_ro=expect_rotot_avg/var_tot_avg;

%% First order sensitivity for parameter rp

% Fixing each outer loop at one sample of parameter rp
for i=1:M
    % Creating the appropriate matrix of parameter values 
    theta_rp1=[ro,repmat(rp(i),M,1),tau];
    for j=1:M
        % Generating the matrix of output values
        volVec(:,j) = EquivalentCircuitModel(theta_rp1(j,:), currVec, timeVec, refSoC, meanOCV, SoC0, order, normCap);
    end
    for k=1:N
        % Taking the mean of each row of the resulting matrix above
        expect_rp1(i,k)=mean(volVec(k,:));
    end
end

% Breaking down the matrix into a row vector and then into a single value
% sensitvity index
var_rp1=var(expect_rp1);
var_rp1_avg=mean(var_rp1);
si_rp=var_rp1_avg/var_tot_avg;

%% Total order sensitvity of parameter rp

% Fixing each outer loop at one sample of all parameters except rp
for i=1:M
    % Creating the appropriate matrix of parameter values 
    theta_rptot=[repmat(ro(i),M,1),rp,repmat(tau(i),M,1)];
    for j=1:M
        % Generating the matrix of output values
        volVec(:,j) = EquivalentCircuitModel(theta_rptot(j,:), currVec, timeVec, refSoC, meanOCV, SoC0, order, normCap);
    end
    for k=1:N
        % Taking the variance of each row of the resulting matrix
        var_rptot(i,k)=var(volVec(k,:));
    end 
end
     
% Breaking down the matrix into a row vector and then into a single value
% sensitvity index
expect_rptot=mean(var_rptot);
expect_rptot_avg=mean(expect_rptot);
sTi_rp=expect_rptot_avg/var_tot_avg;

%% First order sensitivity for parameter tau

% Fixing each outer loop at one sample of parameter tau
for i=1:M
    % Creating the appropriate matrix of parameter values
    theta_tau1=[ro,rp,repmat(tau(i),M,1)];
    for j=1:M
        % Generating the matrix of output values
        volVec(:,j) = EquivalentCircuitModel(theta_tau1(j,:), currVec, timeVec, refSoC, meanOCV, SoC0, order, normCap);
    end
    for k=1:N
        % Taking the mean of each row of the resulting matrix above
        expect_tau1(i,k)=mean(volVec(k,:));
    end
end

% Breaking down the matrix into a row vector and then into a single value
% sensitvity index
var_tau1=var(expect_tau1);
var_tau1_avg=mean(var_tau1);
si_tau=var_tau1_avg/var_tot_avg;

%% Total order sensitvity of parameter tau

% Fixing each outer loop at one sample of all parameters except tau
for i=1:M
    % Creating the appropriate matrix of parameter values
    theta_tautot=[repmat(ro(i),M,1),repmat(rp(i),M,1),tau];
    for j=1:M
        % Generating the matrix of output values
        volVec(:,j) = EquivalentCircuitModel(theta_tautot(j,:), currVec, timeVec, refSoC, meanOCV, SoC0, order, normCap);
    end
    for k=1:N
        % Taking the variance of each row of the resulting matrix
        var_tautot(i,k)=var(volVec(k,:));
    end 
end
     
% Breaking down the matrix into a row vector and then into a single value
% sensitivity index
expect_tautot=mean(var_tautot);
expect_tautot_avg=mean(expect_tautot);
sTi_tau=expect_tautot_avg/var_tot_avg;

