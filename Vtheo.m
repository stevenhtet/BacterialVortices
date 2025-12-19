function [V2] = Vtheo(X,alpha,beta,h,H,N)
%theoretical flow at position X on top plane due to disc of N bottom swimmers

f = 0.57*10^-6*1000;
g = 80*1.3806*10^-11*300*1000;
d =  0.00192;
z = 2*H - h;
x = X(1); y = X(2); r = norm([x y z]);
V2 = alpha*(2*(-9*h*z/r^5 + 15*h*z*(x^2 + y^2)/r^7))*[x y]*N*f*d*2/8/pi/(0.89*10^-9)...
    + beta*3*g*d*2/8/pi/(0.89*10^-9)/r^5*[y*z -x*z]*N;
V2 = [V2 0];