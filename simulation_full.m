%script to simulate the motion of top swimmers subject to full bottom swimmer flows

%parameters
alphaa = 1; %stokeslet dipole strength
betaa = 1;  %rotlet dipole strength
H = 10;     %microwell half-height; cylinder height is D = 2H
initializetopswimmers
N = 1000;   %number of bottom swimmers




deltat = 0.010/4;
tend = 30;
tvec = 0:deltat:tend;
M = length(tvec);
nprogress = round(M/1000);

vmax = 200;  %instantaneous speed of any swimmer is prevented from exceeding vmax       
Ubottom = -Uswimmer;


%initialise bottom swimmer positions
R0 = (rwell-1)*0.5;
x0vec = zeros(N,2);
for i = 1:N
    x0 = -(rwell-1) + 2*(rwell-1)*rand;
    y0 = -(rwell-1) + 2*(rwell-1)*rand;
    while norm([x0 y0])>=(rwell-1)
        x0 = -(rwell-1) + 2*(rwell-1)*rand;
        y0 = -(rwell-1) + 2*(rwell-1)*rand;
    end  
    x0vec(i,:) = [x0 y0];
end

%top swimmer positions and orientations
XMAT = zeros(Ntop,3,M);
PMAT = zeros(Ntop,3,M);

dx = 10^-7;

vthetamat = zeros(M,Ntop);

X0 = Xinit;
X = X0;
P = P0;


for i = 1:M
    if mod(i,nprogress) == 0
    disp([num2str(i/M*100,3) '%'])
    end

    V = 0;
    for j = 1:Ntop
    %flows from bottom swimmers    
    V = Nswimmersbottom(X(j,:),tvec(i),x0vec,Ubottom,alphaa,betaa,h,H);
    VX = Nswimmersbottom(X(j,:)+[dx 0 0],tvec(i),x0vec,Ubottom,alphaa,betaa,h,H);
    VY = Nswimmersbottom(X(j,:)+[0 dx 0],tvec(i),x0vec,Ubottom,alphaa,betaa,h,H);
    
    %hydrodynamic interactions from top swimmers
    Vint = [0 0 0];VXint = Vint; VYint = Vint;
        for k = 1:Ntop
            if k ~= j %flows from other top swimmers
                rr = X(j,:)-X(k,:);
                if norm(rr)>1
            Vint = Vint + swimmertopinstance(X(k,:),P(k,:),X(j,:),H,0,rwell,alphaa,betaa);
            VXint = VXint + swimmertopinstance(X(k,:),P(k,:),X(j,:)+[dx 0 0],H,0,rwell,alphaa,betaa);
            VYint = VYint + swimmertopinstance(X(k,:),P(k,:),X(j,:)+[0 dx 0],H,0,rwell,alphaa,betaa);
                else
            Vint = Vint + swimmertopinstance(X(k,:),P(k,:),X(k,:) + rr/norm(rr),H,0,rwell,alphaa,betaa);
            VXint = VXint + swimmertopinstance(X(k,:),P(k,:),X(k,:) + rr/norm(rr) +[dx 0 0],H,0,rwell,alphaa,betaa);
            VYint = VYint + swimmertopinstance(X(k,:),P(k,:),X(k,:) + rr/norm(rr) +[0 dx 0],H,0,rwell,alphaa,betaa);
                end
            else %self-image flow
             Vint = Vint + swimmertopinstance(X(k,:),P(k,:),X(j,:),H,1,rwell,alphaa,betaa);
            VXint = VXint + swimmertopinstance(X(k,:),P(k,:),X(j,:)+[dx 0 0],H,1,rwell,alphaa,betaa);
            VYint = VYint + swimmertopinstance(X(k,:),P(k,:),X(j,:)+[0 dx 0],H,1,rwell,alphaa,betaa);
            end
        end
    V = V + Vint; VX = VX + VXint; VY = VY + VYint;
    ux = (VX(1)-V(1))/dx;
    vx = (VX(2)-V(2))/dx;
    uy = (VY(1)-V(1))/dx;
    vy = (VY(2)-V(2))/dx;
    e11 = ux; e22 = vy;
    e12 = 1/2*(uy+vx);
    Ep = [e11*P(j,1)+e12*P(j,2), e12*P(j,1)+e22*P(j,2), 0];
    
    %update positions and orientations
    X(j,:) = X(j,:) + deltat*Uswimmer*[P(j,1:2) 0]+ [V(1:2) 0]*deltat;
    P(j,:) = P(j,:)+...
            +cross([0 0 1/2*(vx - uy)],[P(j,1:2) 0])*deltat+...
            +jeffrey*(Ep - dot(Ep,[P(j,1:2) 0])*[P(j,1:2) 0])*deltat+...
            + cross([0 0 Uswimmer*(Rinv)],[P(j,1:2) 0])*deltat;
    end
    
    %steric interactions from top swimmers
    for j = 1:Ntop
        vsteric = [0 0 0];
        for k = 1:Ntop
            if k ~= j
                rstvec = X(j,:) - X(k,:);
                vnew = rstvec/(norm(rstvec))^(nsteric+1)*Csteric;
                if norm(vnew)>vmax
                    vnew = vnew/norm(vnew)*vmax;
                end
                vsteric = vsteric + vnew;
            end
        end
    
    
    %steric interactions with circular wall
    vwall = -Cwall*[X(j,1:2) 0]/norm([X(j,1:2) 0])/(rwell - norm(X(j,1:2)))^(nwall+1);
    if norm(vwall) > vmax
        vwall = vwall/norm(vwall)*vmax;
    end
    X(j,:) = X(j,:) +...
        +vwall*deltat + vsteric*deltat;
        
    %azimuthal component of velocity
    v = (X(j,1:2)-X0(j,1:2))/deltat;
    thetahat = [-X0(j,2) X0(j,1)]/norm(X0(j,1:2));
    vthetamat(i,j) = dot(v,thetahat);
    
    %reflect off circular wall if new position is outside cylinder
    if norm(X(j,1:2))>rwell
        incr = X(j,:) - X0(j,:);
        if norm(incr/deltat) > vmax
            incr = incr/norm(incr)*vmax;
        end
        A = norm(incr)^2;
        B = dot(X0(j,:),incr)*2;
        C = norm(X0(j,:))^2 - rwell^2;
        alpha = 1/2/A*(-B+sqrt(B^2-4*A*C));
        X(j,:) = X0(j,:) + alpha*incr;
    end

    P(j,:) = P(j,:)/norm(P(j,:));
    X0(j,:) = X(j,:);
    end

    XMAT(:,:,i) = X;
    PMAT(:,:,i) = P;
end


vthetavec = mean(vthetamat,2);
