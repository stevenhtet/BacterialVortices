function u = swimmertopinstance(X,phihat,x,H,self,Rwell,alphaa,betaa)

%flow at x due to swimmer at X oriented in direction phihat
%
% We set self = 1 if x = X; this outputs the self-image flows that a swimmer
%experiences
%
%alphaa and betaa are scaling factors for stokeslet and rotlet dipole strengths respectively


% flow singularity strengths parameter values:
% stokeslet dipole strength P = f*2d = 2.19E-6 um uN 
% rotlet dipole stength chi = g*2d = 1.27E-6 um^2 uN 
f = 0.57*10^-6*1000*alphaa;
g = 80*1.3806*10^-11*300*1000*betaa;
d = 3.84/2/1000; 


%compute flows due to non-image singularities
h = H - X(3);
rhat = -[phihat(2) -phihat(1) 0];
xplus = X + d*phihat;
xminus = X - d*phihat;
e = phihat;
G = @(x,e)1/norm(x)*(e+dot(x,e)*x/norm(x)^2);
GD = @(x,d,e)1/norm(x)^2*(1/norm(x)*(dot(d,x)*e-dot(e,x)*d-dot(d,e)*x)+3*dot(e,x)*dot(d,x)*x/norm(x)^3);
D = @(x,e)1/norm(x)^3*(-e+3*dot(x,e)*x/norm(x)^2);
R = @(x,e)cross(e,x)/norm(x)^3;
us = G(x-xplus,e) + G(x-xminus,-e);
ur = R(x-xplus,e)+R(x-xminus,-e);

%compute flows due to top wall image singularities
xplusimg = xplus+2*h*[0 0 1];
xminusimg = xminus+2*h*[0 0 1];
usimg = -G(x-xplusimg,e)+2*h*GD(x-xplusimg,e,[0 0 -1])-2*h^2*D(x-xplusimg,e)+...
        -G(x-xminusimg,-e)+2*h*GD(x-xminusimg,-e,[0 0 -1])-2*h^2*D(x-xminusimg,-e);
urimg = -R(x-xplusimg,e)+2*h*D(x-xplusimg,-rhat)-GD(x-xplusimg,-rhat,[0 0 -1])-GD(x-xplusimg,[0 0 -1],-rhat)+...
        -R(x-xminusimg,-e)+2*h*D(x-xminusimg,rhat)-GD(x-xminusimg,rhat,[0 0 -1])-GD(x-xminusimg,[0 0 -1],rhat);



%compute flows due to circular wall (nearest tangent plane) image
%singularities
ZHAT = [-X(1:2) 0]/norm(X(1:2));
EPHI = [-X(2) X(1) 0]/norm(X(1:2));
EPHIPERP = -[0 0 1];
theta = atan2(e(2),e(1)) - atan2(EPHI(2),EPHI(1));
hh = Rwell - norm(X(1:2));
hhplus = Rwell - norm(X(1:2)) + d*dot(e,ZHAT);
hhminus = Rwell - norm(X(1:2)) - d*dot(e,ZHAT);
XPLUS = X + 2*hh*(-ZHAT) + d*(phihat - 2*dot(phihat,ZHAT)*ZHAT);
XMINUS = X + 2*hh*(-ZHAT) - d*(phihat - 2*dot(phihat,ZHAT)*ZHAT);
US = -G(x-XPLUS,cos(theta)*EPHI + sin(theta)*ZHAT) +...
     2*hhplus*GD(x-XPLUS,cos(theta)*EPHI - sin(theta)*ZHAT,ZHAT)+...
    +2*hhplus^2*D(x-XPLUS,-cos(theta)*EPHI + sin(theta)*ZHAT)+...
    -G(x-XMINUS,cos(theta+pi)*EPHI + sin(theta+pi)*ZHAT) +...
     2*hhminus*GD(x-XMINUS,cos(theta+pi)*EPHI - sin(theta+pi)*ZHAT,ZHAT)+...
    +2*hhminus^2*D(x-XMINUS,-cos(theta+pi)*EPHI + sin(theta+pi)*ZHAT);
UR = cos(theta)*(-R(x-XPLUS,EPHI) + 2*hhplus*D(x-XPLUS,EPHIPERP) - GD(x-XPLUS,EPHIPERP,ZHAT) - GD(x-XPLUS,ZHAT,EPHIPERP))+...
    -sin(theta)*R(x-XPLUS,ZHAT)+...
    cos(theta+pi)*(-R(x-XMINUS,EPHI) + 2*hhminus*D(x-XMINUS,EPHIPERP) - GD(x-XMINUS,EPHIPERP,ZHAT) - GD(x-XMINUS,ZHAT,EPHIPERP))+...
    -sin(theta+pi)*R(x-XMINUS,ZHAT);

%put together image and non-image flows
u = f*(usimg + (1-self)*us + US)+g*(urimg + (1-self)*ur + UR);    
u = u/8/pi/(0.89*10^-9);
