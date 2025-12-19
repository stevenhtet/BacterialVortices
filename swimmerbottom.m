function u = swimmerbottom(x,t,x0,U,h,H,alphaa,betaa)
%flow at position x at time t due to one bottom at position x0, 
%swimming in a concentric circle with speed U
[phi0, r] = cart2pol(x0(1),x0(2));
omega = U/r;
phi = phi0 + t*omega;
u = swimmerbottominstance(r,phi,x,h,H,sign(U),alphaa,betaa);

