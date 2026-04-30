%该函数用于计算GPP，Topt作为参数定值
function GPP=fn2_2(FPAR,PPFD,ta,vpd,co2,optimalParams)
tmin=optimalParams(5);
tmax=optimalParams(6);
vpd0=optimalParams(1);
kcmax=optimalParams(2);
theta=optimalParams(3);
topt=optimalParams(4);

ts=(ta-tmin).*(ta-tmax)./((ta-tmin).*(ta-tmax)-(ta-topt).^(2));
[row,col]=find(ta<-10);
for i=1:1:length(row)
    ts(row(i),col(i))=0;
end
ft=min(1,max(0,ts));
fvpd=vpd0./(vpd0+vpd);
fco2 = (co2.* fvpd -theta )./(co2.* fvpd + 2.*theta);
GPP=FPAR.*PPFD.*kcmax.*fco2.*fvpd.*ft;
end
