function [y] = test_function(a,b,x)
%A Test Function used to check if the sensitivity analysis program works
%   dot multiplication is used here for element wise matrix multiplication
y=a*exp(-b.*x);
end

