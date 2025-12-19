%script to plot numerical and theoretical flow fields due to a disc of bottom swimmers

figure
nnn = 10;       %quiver plot grid resolution
factorr = 0.25; %arrow scaling factor

H = 10; h = 0.5; U = 20; 


xx = linspace(-20,20,nnn);
N = 1000;
phivec = linspace(0,2*pi,N+1); phivec(end) = [];
x0vec = zeros(N,2);
VMAT = zeros(nnn,nnn);
V2MAT = zeros(nnn,nnn);

rwell = 20;
for plotindex = 1:3
    if plotindex == 1
        alphaa = 0; betaa = 1;
    elseif plotindex == 2
        alphaa = 1; betaa = 0;
    elseif plotindex == 3
        alphaa = 1; betaa = 1;
    end
    
    %populate bottom swimmers
    for i = 1:N
        x0 = -rwell + 2*rwell*rand;
        y0 = -rwell + 2*rwell*rand;
        while norm([x0 y0])>=rwell
            x0 = -rwell + 2*rwell*rand;
            y0 = -rwell + 2*rwell*rand;
        end
        x0vec(i,:) = [x0 y0];
    end
    
    %compute flow fields
    for i = 1:nnn
        for j = 1:nnn
            x = xx(i); y = xx(j); z = 2*H-h;
            r = (x^2 + y^2 + z^2)^0.5;
            V = Nswimmersbottom([xx(i) xx(j) H],0,x0vec,U,alphaa,betaa,h,H);
            V2 = Vtheo([xx(i) xx(j) H],alphaa,betaa,h,H,N);V2(end) = [];
            VMAT(i,j) = norm(V(1:2));
            V2MAT(i,j) = norm(V2(1:2));
        end
    end
    
    %plot flow fields
    for i = 1:nnn
        for j = 1:nnn
            x = xx(i); y = xx(j);
            if x^2 + y^2 <= rwell^2
           
            subplot(2,3,1+(plotindex-1))
            hold on
            aaa = quiver(xx(i),xx(j),factorr*VXMAT(i,j),factorr*VYMAT(i,j),0,'b');
            aaa.MaxHeadSize = 2;
    
            subplot(2,3,4+(plotindex-1))
            hold on
            bbb = quiver(xx(i),xx(j),factorr*VX2MAT(i,j),factorr*VY2MAT(i,j),0,'r');
            bbb.MaxHeadSize = 2;
            drawnow
            end
        end
    end
    
    %format plot labels
    subplot(2,3,1+(plotindex-1))
    xlim([-21 21])
    ylim([-21 21])
    xlabel('x (μm)')
    ylabel('y (μm)')
    phivec = linspace(0,2*pi,500);
    plot(20*cos(phivec),20*sin(phivec),'k:')
    title(['Numerics, \alpha = ' num2str(alphaa), ' \beta = ' num2str(betaa)])
    
    subplot(2,3,4+(plotindex-1))
    xlim([-21 21])
    ylim([-21 21])
    xlabel('x (μm)')
    ylabel('y (μm)')
    phivec = linspace(0,2*pi,500);
    plot(20*cos(phivec),20*sin(phivec),'k:')
    title(['Theory, \alpha = ' num2str(alphaa), ' \beta = ' num2str(betaa)])
end



