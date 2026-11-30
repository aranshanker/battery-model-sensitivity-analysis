
clear
clc
close all % close all figures

% Defining x domain, parameters and number of points sampled
M = 1000; % Number of points sampled
x = linspace(1,10,100); % Define x domain 
N = numel(x);
mean_a = 3;
var_a = 0.5; 
mean_b = 3;
var_b = 0.5;

% Parameter distributions
% Random normal distributions: 
%a = mean_a+sqrt(var_a)*randn(M,1); 
%b = mean_b+sqrt(var_b)*randn(M,1);
a=lhsnorm(mean_a,sqrt(var_a),M);
b=lhsnorm(mean_b,sqrt(var_b),M);

% Plotting parameter distributions
figure('Name','Distribution of a')
histogram(a,20) % could relate no. of bins to M
title('Distribution of Parameter a')
xlabel('Value of Parameter a')
ylabel('Number of Sample Points')

figure('Name','Distribution of b')
histogram(b,20)
title('Distribution of Parameter b')
xlabel('Value of Parameter b')
ylabel('Number of Sample Points')


%% Uncertainty Analysis

% Plotting the ouput curves for each set of parameter samples
figure('Name','Test Model Output for Various Parameter Samples')

for i=1:M
    % Propagating the uncertainty in all parameters through the model
    y(i,:)=test_function(a(i),b(i),x); 
    plot(x,y(i,:))
    hold on 
end
title('Test Model Output for Various Parameter Samples')
xlabel('x')
ylabel('y')
hold off

% Calculating total uncertainty in the output
var_tot=var(y);
var_tot_avg=mean(var_tot);

%% First order sensitivity for parameter a

% Fixing each outer loop at one sample of parameter a
for i=1:M
    for j=1:M
        % Generating the matrix of output values for each sample of all
        % parameters except a
        y(j,:)=test_function(a(i),b(j),x);
    end
    for k=1:N
        % Taking the mean of each column of the resulting matrix of output
        % values
        expect_a1(i,k)=mean(y(:,k));
    end
end

% Breaking down the matrix into a row vector and then into a single value
% sensitivity index
var_a1=var(expect_a1);
var_a1_avg=mean(var_a1);
si_a=var_a1_avg/var_tot_avg;

%% Total order sensitvity of parameter a

% Fixing each outer loop at one sample of all parameters except a
for i=1:M
    for j=1:M
        % Generating the matrix of output values for each parameter a sample 
        % over the domain 
        y(j,:)=test_function(a(j),b(i),x);
    end
    for k=1:N
        % Taking the variance of each column of the resulting matrix
        var_atot(i,k)=var(y(:,k));
    end 
end
    
% Breaking down the matrix into a row vector and then into a single value
% sensitvity index
expect_atot=mean(var_atot);
expect_atot_avg=mean(expect_atot);
sTi_a=expect_atot_avg/var_tot_avg;

%% First order sensitivity for parameter b

% Fixing each outer loop at one sample of parameter b
for i=1:M
    for j=1:M
        % Generating the matrix of output values
        y(j,:)=test_function(a(j),b(i),x);
    end
    for k=1:N
        % Taking the mean of each column of the resulting matrix
        expect_b(i,k)=mean(y(:,k));
    end
end

% Breaking down the matrix into a row vector and then into a single value
% sensitvity index
var_b1=var(expect_b);
var_b1_avg=mean(var_b1);
si_b=var_b1_avg/var_tot_avg;

%% Total sensitivity for parameter b

% Fixing each outer loop at one sample of all parameters except a
for i=1:M
    for j=1:M
        % Generating the matrix of output values
        y(j,:)=test_function(a(i),b(j),x);
    end
    for k=1:N
        % Taking the variance of each column of the resulting matrix
        var_btot(i,k)=var(y(:,k));
    end 
end
 
% Breaking down the matrix into a row vector and then into a single value
% sensitvity index
expect_btot=mean(var_btot);
expect_btot_avg=mean(expect_btot);
sTi_b=expect_btot_avg/var_tot_avg;
