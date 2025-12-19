% plot <Phi> against N for different values of beta

figure
theo = 0; %full simulations (theo = 0) or theoretical flows (theo = 1)


NEND = 4000;
NVECC = 0:500:NEND;
BETAVEC = [0 1/3 2/3 1];
colourvec = 'bmrk';
symbolvec = 'osd^';

for colourindex = 1:4
colour = colourvec(colourindex);
symbol = symbolvec(colourindex);
betaa = BETAVEC(colourindex);
for indd = 1:length(NVECC)
    alphaa = 1;

    %plot data points
    if theo == 1
        load(['data\theo_H = 10_alpha = ' num2str(alphaa) '_beta = ' num2str(betaa) '_N = ' num2str(NVECC(indd)) '.mat'], 'vthetamat')
    else
        load(['data\full_H = 10_alpha = ' num2str(alphaa) '_beta = ' num2str(betaa) '_N = ' num2str(NVECC(indd)) '.mat'], 'vthetamat')
    end  
    signmat = sign(vthetamat);
    ccwvec = (mean(signmat,2)+1)/2;
    phivec = ccwvec(round(end/2):end);
    PHIVEC(indd) = mean(phivec);
    SDVEC(indd) = sqrt(var(phivec));
end
hold on
errorbar(NVECC,PHIVEC,SDVEC,symbol,'Color',colour,'MarkerFaceColor',colour,'MarkerSize',8)

%fit curve
myfittype = fittype('A0+(A1-A0)*(-tanh((N-N0)./delta)+1)/2','independent',{'N'},'coefficients',{'N0','delta','A0','A1'});
myfit = fit(NVECC',PHIVEC',myfittype,'StartPoint',[4000,2000,1,1]);
N0 = myfit.N0; delta = myfit.delta; A0 = myfit.A0; A1 = myfit.A1;
fplot(@(N)A0+(    A1-A0)*(-tanh((N-N0)./delta)+1)/2,[0 NEND],colour,'HandleVisibility','off')

ylim([0 1])
ylabel('\langle \Phi \rangle')
xlabel('N')
end

if theo == 1
    title('Theoretical flows, D/R = 1, \alpha = 1, \beta varied')
else 
    title('Full simulations, D/R = 1, \alpha = 1, \beta varied')
end
plot([0 NEND],[0.5 0.5],'k--','HandleVisibility','off')
legend('\beta = 0','\beta = 1/3','\beta = 2/3','\beta = 1')