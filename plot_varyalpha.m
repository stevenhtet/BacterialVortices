% plot <Phi> against N for different values of alpha

figure
theo = 0; %full simulations (theo = 0) or theoretical flows (theo = 1)

NVEC = [0:500:3500 4000];
ALPHAVEC = [0 1/3 2/3 1];
colourvec = 'bmrk';
symbolvec = 'osd^';

for colourindex = 1:4
    colour = colourvec(colourindex);
    symbol = symbolvec(colourindex);
    alpha = ALPHAVEC(colourindex);
    %plot data points
    for ind = 1:length(NVEC)
        if theo == 1
            load(['data\theo_H = 10_alpha = ' num2str(alpha) '_beta = 1_N = ' num2str(NVEC(ind)) '.mat'],'vthetamat')
        else
            load(['data\full_H = 10_alpha = ' num2str(alpha) '_beta = 1_N = ' num2str(NVEC(ind)) '.mat'],'vthetamat')
        end
        
        signmat = sign(vthetamat);
        ccwvec = (mean(signmat,2)+1)/2;
        phivec = ccwvec(round(end/2):end);
        PHIVEC(ind) = mean(phivec);
        SDVEC(ind) = sqrt(var(phivec));
    end
    hold on
    errorbar(NVEC,PHIVEC,SDVEC,symbol,'Color',colour,'MarkerFaceColor',colour,'MarkerSize',8)
    
    %fit curve
    myfittype = fittype('A0+(A1-A0)*(-tanh((N-N0)./delta)+1)/2','independent',{'N'},'coefficients',{'N0','delta','A0','A1'});
    myfit = fit(NVEC',PHIVEC',myfittype,'StartPoint',[4000,2000,1,0]);
    N0 = myfit.N0; delta = myfit.delta; A0 = myfit.A0; A1 = myfit.A1;
    fplot(@(N)A0+(    A1-A0)*(-tanh((N-N0)./delta)+1)/2,[0 4000],colour,'HandleVisibility','off')
    ylim([0 1])
    ylabel('\langle \Phi \rangle')
    xlabel('N')
end

title('Theoretical flows, D = 20 μm, \beta = 1, \alpha varied')
legend('\alpha = 0','\alpha = 1/3','\alpha = 2/3','\alpha = 1')
plot([0 4000],[0.5 0.5],'k--','HandleVisibility','off')