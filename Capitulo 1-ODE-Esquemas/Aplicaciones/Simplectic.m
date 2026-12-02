close all; clear all; clc;
%%%%%%%%%%%%%%%%%%%%%%%%%%%
q(1)=0.1;
p(1)=0.2;
m=0.1;
%%%%%%%%%%%%%%%%%%%%%%%%%%%
V=@(x) -sin(x);
dt = 0.2;
numSteps = 1000;

for k=1:numSteps
    p(k+1)=p(k)+dt*(V(k))*q(k);
    q(k+1)=q(k)+(1./m)*dt*(p(k+1));
end 

plot(q, p, 'b', 'LineWidth', 2); grid on
view(2)
%%%%%%%%%%%%%%%%%%%%%%%%%%%