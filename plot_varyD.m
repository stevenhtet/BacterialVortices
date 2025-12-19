% plot <Phi> against N for different values of D

figure
theo = 0; %full simulations (theo = 0) or theoretical flows (theo = 1)

NVEC = 0:500:4000;
HVEC = [5 10 15 20];
colourvec = 'bmrk';
symbolvec = 'osd^';

for colourindex = theo+1:4
colour = colourvec(colourindex);
symbol = symbolvec(colourindex);
H = HVEC(colourindex);

%plot data points
for ind = 1:length(NVEC)
    if theo == 1
        load(['data\theo_H = ' num2str(H) '_alpha = 1_beta = 1_N = ' num2str(NVEC(ind)) '.mat'],'vthetamat')
    else
        load(['data\full_H = ' num2str(H) '_alpha = 1_beta = 1_N = ' num2str(NVEC(ind)) '.mat'],'vthetamat')
    end
    signmat = sign(vthetamat);
    ccwvec = (mean(signmat,2)+1)/2;
    phivec = ccwvec(round(end/2):end);
    PHIVEC(ind) = mean(phivec);
    SDVEC(ind) = sqrt(var(phivec));
end
hold on
errorbar(NVEC,PHIVEC,SDVEC,symbol,'Color',colour,'MarkerFaceColor',colour,'MarkerSize',7)

%fit curve
myfittype = fittype('A0+(A1-A0)*(-tanh((N-N0)./delta)+1)/2','independent',{'N'},'coefficients',{'N0','delta','A0','A1'});
myfit = fit(NVEC',PHIVEC',myfittype,'StartPoint',[2000*colourindex/2,2000,1,0]);
N0 = myfit.N0; delta = myfit.delta; A0 = myfit.A0; A1 = myfit.A1;
fplot(@(N)A0+(    A1-A0)*(-tanh((N-N0)./delta)+1)/2,[0 4000],colour,'HandleVisibility','off')
ylim([0 1])
ylabel('\langle \Phi \rangle')
xlabel('N')
end

if theo == 1
    legend('D = 1','D = 1.5','D = 2')
else
    legend('D = 0.5','D = 1','D = 1.5','D = 2')
end

if theo == 1
    title('Theoretical flows, \alpha = \beta = 1, D varied')
else
    title('Full simulations, \alpha = \beta = 1, D varied')
end

plot([0 4000],[0.5 0.5],'k--','HandleVisibility','off')
