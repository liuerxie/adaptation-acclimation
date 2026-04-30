%%%该函数用于计算GPP（EC-LUE模型）
function GPP=fn2(FPAR,PPFD,ta,vpd,co2,topt,optimalParams)
tmin=optimalParams(4);
tmax=optimalParams(5);
vpd0=optimalParams(1);
kcmax=optimalParams(2);
theta=optimalParams(3);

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
