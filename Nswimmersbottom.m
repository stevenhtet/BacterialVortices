function u = Nswimmersbottom(x,t,x0vec,U,alphaa,betaa,h,H)
%flow at position x at time t due to bottom swimmers at positions x0vec, 
%each swimming in concentric circles with speed U
u = 0;
for i = 1:size((x0vec),1)
    u = u + swimmerbottom(x,t,x0vec(i,:),U,h,H,alphaa,betaa);
end

