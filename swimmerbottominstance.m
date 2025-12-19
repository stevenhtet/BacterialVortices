function u = swimmerbottominstance(r,phi,x,h,H,sign,alphaa,betaa)
%flow at x due to one bottom swimmer at (r,phi), oriented in the azimuthal
%direction

% flow singularity strengths parameter values:
% stokeslet dipole strength P = f*2d = 2.19E-6 um uN 
% rotlet dipole stength chi = g*2d = 1.27E-6 um^2 uN 
f = 0.57*10^-6*1000;
g = 80*1.3806*10^-11*300*1000;
d = 3.84/2/1000; 

%compute flows due to non-image singularities
rhat = [cos(phi) sin(phi) 0];
phihat = [-sin(phi) cos(phi) 0];
xplus = -(H-h)*[0 0 1]+r*rhat +sign*d*phihat;
xminus = -(H-h)*[0 0 1]+r*rhat -sign*d*phihat;
e = sign*phihat;
G = @(x,e)1/norm(x)*(e+dot(x,e)*x/norm(x)^2);
GD = @(x,d,e)1/norm(x)^2*(1/norm(x)*(dot(d,x)*e-dot(e,x)*d-dot(d,e)*x)+3*dot(e,x)*dot(d,x)*x/norm(x)^3);
D = @(x,e)1/norm(x)^3*(-e+3*dot(x,e)*x/norm(x)^2);
R = @(x,e)cross(e,x)/norm(x)^3;
us = G(x-xplus,e) + G(x-xminus,-e);

%compute flows due to bottom wall image singularities
xplusimg = xplus-2*h*[0 0 1];
xminusimg = xminus-2*h*[0 0 1];
usimg = -G(x-xplusimg,e)+2*h*GD(x-xplusimg,e,[0 0 1])-2*h^2*D(x-xplusimg,e)+...
        -G(x-xminusimg,-e)+2*h*GD(x-xminusimg,-e,[0 0 1])-2*h^2*D(x-xminusimg,-e);
ur = R(x-xplus,e)+R(x-xminus,-e);
urimg = -R(x-xplusimg,e)+2*h*D(x-xplusimg,-sign*rhat)-GD(x-xplusimg,-sign*rhat,[0 0 1])-GD(x-xplusimg,[0 0 1],-sign*rhat)+...
        -R(x-xminusimg,-e)+2*h*D(x-xminusimg,sign*rhat)-GD(x-xminusimg,sign*rhat,[0 0 1])-GD(x-xminusimg,[0 0 1],sign*rhat);

%put together image and non-image flows
u = alphaa*f*(us+usimg)+betaa*g*(ur+urimg);    
u = u/8/pi/(0.89*10^-9);




