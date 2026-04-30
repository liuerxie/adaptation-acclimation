
%%  Extracting Topt
clc
clear;

NIRv_all=[];
Temp_all=[];
for iY=1982:2018
    Tempyear=load(['E:\GPP-estimate-TP\data\Tp_Tmp\CMFD 8daymean\',num2str(iY),'.mat']);
    NIRvyear=load(['E:\GPP-estimate-TP\data\Tp_NIRv\AVHRR_005D_8d\',num2str(iY),'.mat']);
    Tempyear=Tempyear.Tmp_8daymean_oneyear;
    NIRvyear=NIRvyear.file_oneyear;
    Temp_all=cat(3,Temp_all,Tempyear);
    NIRv_all=cat(3,NIRv_all,NIRvyear);

end

VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;


Topt=nan(286,642);
Topt2=nan(286,642);

for ii=1:1:286
    for jj=1:1:642
            Ta(:,1)=floor(Temp_all(ii,jj,:))+0.5;
            NIRv(:,1)=NIRv_all(ii,jj,:);
            
            Ta_NIRv=[Ta,NIRv];
            [row,col]=find(isnan(Ta_NIRv));
            Ta_NIRv(row,:)=[];
            if isempty(Ta_NIRv)
                Topt(ii,jj)=nan;
            else
                 
                [row,col]=find(Ta_NIRv(:,1)<0);
                Ta_NIRv(row,:)=[];
                if (length(Ta_NIRv)<20)
                    Topt(ii,jj)=0;
                else
                    Ta_NIRv_Sort=sortrows(Ta_NIRv);
                    A1 = Ta_NIRv_Sort(:,1);
                    A2 = Ta_NIRv_Sort(:,2);
                    B1 = unique(A1);
                    B2 = arrayfun(@(a)prctile(A2(A1==a),90,'all'),B1);
                    Ta_NIRv2 = [B1 B2];
                    windowSize = 3; 
                    y1=filter((1/windowSize)*ones(1,windowSize),1,Ta_NIRv2(:,2));
                    Ta_NIRv3=[B1,y1];
%                   
                    if (length(Ta_NIRv3)<5)
                        Topt(ii,jj)=nan;
                        
                    else
                        NIRv_max=max(Ta_NIRv3(fix(length(Ta_NIRv3(:,2))/2):end,2),[],'all','omitnan');
                        [row,col]=find(Ta_NIRv3(:,2)==NIRv_max);
                        [n,m]=size(Ta_NIRv3);
                        if (row(1)==1 || row(1) == n)
                            Topt(ii,jj)=nan;
                        else
                             Topt(ii,jj)=Ta_NIRv3(row(end),1);
                        end
                    end
                end   
            end
   end
end



%% Predicting future CMIP6 scenarios Topt

str2=["ssp126";"ssp245";"ssp370";"ssp585"];
for is=1:4
    for iY=2040:2080
        for iYstar=iY-18:iY+18
         for iM=1:12
             [TA(:,:,iM),R]=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\TA\TA-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
         end
             TA_mean(:,:,iYstar-(iY-18)+1)=nanmean(TA,3);
             TA_meanall=nanmean(TA_mean,3);
        end
        Topt=TA_meanall*0.654+11.396;
         geotiffwrite(['E:\\GPP-estimate-TP\result\Topt-future\Topt-',char(str2(is)),'-',num2str(iY),'.tif'],Topt,R);
    end
end

%% Use the GSA to calibrate the parameters in the EC-LUE model
clc
clear all
close all


sitedata_all=readtable(['E:\\GPP-estimate-TP\data\GPP-month\Site-data-all2.csv']);
sitedata_all=table2array(sitedata_all);


for ww=1:1000
    gpp=sitedata_all(:,5);
    PPFD=sitedata_all(:,8);
    FPAR=sitedata_all(:,9);
    ta=sitedata_all(:,6);
    vpd=sitedata_all(:,7);
    co2=sitedata_all(:,10);
    topt=sitedata_all(:,11);
    vpd(vpd<0)=0;

    lowerBound = [0;0;30;-20;30]; 
    upperBound = [3;10;100;10;50]; 
    initialParams = [1;0.5;50;0;40];
    
  
    initialTemperature = 100000; 
    finalTemperature = 0.1; 
    coolingRate = 0.99; 
    step = 0.02; 
    k = 2; 
    
    currentParams = initialParams;
    currentError = targetFunc(currentParams,topt,ta,vpd,co2,FPAR,PPFD,gpp);
    bestParams = currentParams;
    bestError = currentError;
    n = 1;
    m = 1;
    p = 1;
    len = size(initialParams,1);
    while initialTemperature > finalTemperature
        d = -step + 2*step*rand(len,1);
        newParams = currentParams + d; 
        newParams = max(newParams, lowerBound); 
        newParams = min(newParams, upperBound);
        
        newError = targetFunc(newParams,topt,ta,vpd,co2,FPAR,PPFD,gpp); 
 
    
        Ws=newParams(1)./(newParams(1)+vpd);
        Cs=(co2.* Ws -newParams(3) )./(co2.* Ws + 2.*newParams(3));
        if any(Ws<0)||any(Ws>1)||any(Cs<0)||any(Cs>1)
            initialTemperature = initialTemperature * coolingRate; % 降温
            n = n + 1;
            continue
        else
            if newError < currentError || rand > exp((currentError - newError) / k / initialTemperature)
               
                currentParams = newParams; 
                currentError = newError;
                m = m + 1;
                if newError < bestError
                    bestParams = newParams; 
                    bestError = newError;
                    p = p + 1;
                end
            end
        end
        initialTemperature = initialTemperature * coolingRate; 
        n = n + 1;
    end 
    disp(['VPD0=',num2str(bestParams(1))]);
    disp(['εmax=',num2str(bestParams(2))]);
    disp(['φ=',num2str(bestParams(3))]);
   
    gpp_pre=fn2(FPAR,PPFD,ta,vpd,co2,topt,bestParams);
    bestParams1=bestParams;
 
    gpp_real=gpp;
    gpp_real_mean=mean(gpp_real,'omitnan');
    n=length(gpp_real);
    R2=1-sum((gpp_real-gpp_pre).^2)./sum((gpp_real-gpp_real_mean).^2);
    RMSE=sqrt((sum((gpp_real-gpp_pre).^2)/n));
    ME=(sum(gpp_real-gpp_pre))./n;

    R2all(ww)=R2;
    RMSEall(ww)=RMSE;
    MEall(ww)=ME;
    bestParamsall(ww,:)=bestParams1;




gpp=sitedata_all(:,5);
PPFD=sitedata_all(:,8);
FPAR=sitedata_all(:,9);
ta=sitedata_all(:,6);
vpd=sitedata_all(:,7);
co2=sitedata_all(:,10);

vpd(vpd<0)=0;


lowerBound = [0;0;30;10;-20;30]; 
upperBound = [3;1;100;25;10;50]; 
initialParams = [1;0.5;50;15;0;40];


initialTemperature = 100000; 
finalTemperature = 0.1;
coolingRate = 0.99; 
step = 0.02; 
k = 2;

currentParams = initialParams;
currentError = targetFunc2(currentParams,ta,vpd,co2,FPAR,PPFD,gpp);
bestParams = currentParams;
bestError = currentError;
n = 1;
m = 1;
p = 1;
len = size(initialParams,1);
while initialTemperature > finalTemperature
    d = -step + 2*step*rand(len,1);
    newParams = currentParams + d; 
    newParams = max(newParams, lowerBound); 
    newParams = min(newParams, upperBound);
    
    newError = targetFunc2(newParams,ta,vpd,co2,FPAR,PPFD,gpp);


    Ws=newParams(1)./(newParams(1)+vpd);
    Cs=(co2.* Ws -newParams(3) )./(co2.* Ws + 2.*newParams(3));
    if any(Ws<0)||any(Ws>1)||any(Cs<0)||any(Cs>1)
        initialTemperature = initialTemperature * coolingRate; % 降温
        n = n + 1;
        continue
    else
        if newError < currentError || rand > exp((currentError - newError) / k / initialTemperature)

            currentParams = newParams;
            currentError = newError;
            m = m + 1;
            if newError < bestError
                bestParams = newParams; 
                bestError = newError;
                p = p + 1;
            end
        end
    end
    initialTemperature = initialTemperature * coolingRate; 
    n = n + 1;
end 
disp(['VPD0=',num2str(bestParams(1))]);
disp(['εmax=',num2str(bestParams(2))]);
disp(['φ=',num2str(bestParams(3))]);
disp(['Topt=',num2str(bestParams(4))]);

gpp_pre=fn2_2(FPAR,PPFD,ta,vpd,co2,bestParams);
bestParams2=bestParams;

gpp_real=gpp;
R = corrcoef(gpp_real,gpp_pre);
R2=roundn(R(1,2)^2,-3);
RMSE=roundn(sqrt((sum((gpp_real-gpp_pre).^2)/length(gpp_real))),-3);
ME=roundn((sum(gpp_real-gpp_pre))./length(gpp_real),-3);

R2all2(ww)=R2;
RMSEall2(ww)=RMSE;
MEall2(ww)=ME;
bestParamsall2(ww,:)=bestParams2;

end


%% Calculate GPP during historical periods
clc
clear all
optimalParams_with=[1.6118;0.5579;49.9996;-1.7131;40.0508];

optimalParams_without=[1.6271;0.5874;50.0031;14.1296;-3.1027;40.1692];



[Topt,R]=geotiffread('E:\\GPP-estimate-TP\result\Topt.tif');

for iY=1982:1:2018
    PPFD_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-PPFD-month\',num2str(iY),'.mat'];
    FPAR_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-FAPAR-month\',num2str(iY),'.mat'];
    Ta_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-TA-month\',num2str(iY),'.mat'];
    VPD_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-VPD-month\',num2str(iY),'.mat'];
    CO2_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-CO2-month\',num2str(iY),'.mat'];
    PPFD0=struct2array(load(PPFD_file));
    FPAR0=struct2array(load(FPAR_file));
    Ta0=struct2array(load(Ta_file));
    VPD0=struct2array(load(VPD_file));
    co20=struct2array(load(CO2_file));
    for doy=1:1:12
        PPFD=PPFD0(:,:,doy);
        FPAR=FPAR0(:,:,doy);
        Ta=Ta0(:,:,doy);
        VPD=VPD0(:,:,doy);
        co2=co20(:,:,doy);
        VPD(VPD<0)=0;
        GPP=fn2(FPAR,PPFD,Ta,VPD,co2,Topt,optimalParams_with);
        geotiffwrite(['E:\\GPP-estimate-TP\result\GPP-with-Topt-re\GPP-',num2str(iY),num2str(doy,'%02d'),'.tif'],GPP,R)
    end

end
%%%%%%%%%%%%%%  %%%%%%%%%%%%%%%

for iY=1982:1:2018
    PPFD_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-PPFD-month\',num2str(iY),'.mat'];
    FPAR_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-FAPAR-month\',num2str(iY),'.mat'];
    Ta_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-TA-month\',num2str(iY),'.mat'];
    VPD_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-VPD-month\',num2str(iY),'.mat'];
    CO2_file=['E:\GPP-estimate-TP\data\CMFD-month\Tp-CO2-month\',num2str(iY),'.mat'];
    PPFD0=struct2array(load(PPFD_file));
    FPAR0=struct2array(load(FPAR_file));
    Ta0=struct2array(load(Ta_file));
    VPD0=struct2array(load(VPD_file));
    co20=struct2array(load(CO2_file));
    for doy=1:1:12
        PPFD=PPFD0(:,:,doy);
        FPAR=FPAR0(:,:,doy);
        Ta=Ta0(:,:,doy);
        VPD=VPD0(:,:,doy);
        co2=co20(:,:,doy);
        VPD(VPD<0)=0;
        GPP=fn2_2(FPAR,PPFD,Ta,VPD,co2,optimalParams_without);
        geotiffwrite(['E:\\GPP-estimate-TP\result\GPP-without-Topt-re\GPP-',num2str(iY),num2str(doy,'%02d'),'.tif'],GPP,R)
    end

end

clc
clear all
for iY=1982:2018
    for iM=5:10
        [GPP1(:,:,iM-4),R]=geotiffread(['E:\\GPP-estimate-TP\result\GPP-with-Topt-re\GPP-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        GPP2(:,:,iM-4)=geotiffread(['E:\\GPP-estimate-TP\result\GPP-without-Topt-re\GPP-',num2str(iY),num2str(iM,'%02d'),'.tif']);
    end
    GPP1_mean(:,:,iY-1981)=nanmean(GPP1,3);
    GPP2_mean(:,:,iY-1981)=nanmean(GPP2,3);
    geotiffwrite(['E:\\GPP-estimate-TP\result\GPP-with-Topt-re\GPP-seasonmean-',num2str(iY),'.tif'],GPP1_mean(:,:,iY-1981),R)
    geotiffwrite(['E:\\GPP-estimate-TP\result\GPP-without-Topt-re\GPP-seasonmean-',num2str(iY),'.tif'],GPP2_mean(:,:,iY-1981),R)
end
GPP1_meanall=nanmean(GPP1_mean,3);
GPP2_meanall=nanmean(GPP2_mean,3);
geotiffwrite(['E:\\GPP-estimate-TP\result\GPP-with-Topt-re\GPP-seasonmean-mutiyear-with-Topt.tif'],GPP1_meanall,R)
geotiffwrite(['E:\\GPP-estimate-TP\result\GPP-without-Topt-re\GPP-seasonmean-mutiyear-without-Topt.tif'],GPP2_meanall,R)

%% Predicting future scenarios GPP
clc
clear all
optimalParams_without=[1.6271;0.5874;50.0031;14.1296;-3.1027;40.1692];
str2=["ssp126";"ssp245";"ssp370";"ssp585"];
[~,R]=geotiffread('E:\GPP-estimate-TP\result\Topt.tif');
for is=1:4
for iY=2040:2080
    for iM=1:1:12
        [TA,~]=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\TA\TA-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        FPAR=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\FAPAR\FAPAR-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        PPFD=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\PPFD\PPFD-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);

        VPD=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\VPD\VPD-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        CO2=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\CO2\CO2-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        GPP=fn2_2(FPAR,PPFD,TA,VPD,CO2,optimalParams_without);
        geotiffwrite(['E:\GPP-estimate-TP\result\GPP-Future-without-re\GPP-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif'],GPP,R)
    end

end
end

clc
clear all
optimalParams_with=[1.6118;0.5579;49.9996;-1.7131;40.0508];

[Topt,R]=geotiffread('E:\GPP-estimate-TP\result\Topt.tif');
str2=["ssp126";"ssp245";"ssp370";"ssp585"];
for is=1:4
for iY=2040:2080
    for iM=1:1:12
        [TA,~]=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\TA\TA-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        FPAR=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\FAPAR\FAPAR-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        PPFD=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\PPFD\PPFD-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);

        VPD=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\VPD\VPD-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        CO2=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\CO2\CO2-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif']);
        GPP=fn2(FPAR,PPFD,TA,VPD,CO2,Topt,optimalParams_with);
        geotiffwrite(['E:\GPP-estimate-TP\result\GPP-Future-without-Topt-re\GPP-',char(str2(is)),'-',num2str(iY),num2str(iM,'%02d'),'.tif'],GPP,R)
    end

end
end

%% plot Figure1
clear all
close all

nRows = 1; 
nCols = 3; 
addpath('E:\GPP-estimate-TP\code\m_map')
pre=load('F:\GPP-estimate-TP\data\mean annual precipitation.mat');
pre_mean=struct2array(pre);
t_mean=load('F:\GPP-estimate-TP\data\mean annual temperature.mat');
T_mean=struct2array(t_mean);


gap = [0.005, 0.019]; 
marg_h = [0.03, 0.03]; 
marg_w = [0.05, 0.13]; 


set (gcf,'units','centimeters','Position',[15,6,21,7]); %[15,6,10,8]
ha = tight_subplot(nRows, nCols, gap, marg_h, marg_w);

axes(ha(1)); 
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');

GPP_site=readtable('E:\GPP-estimate-TP\data\GPP-month\GPP-site.xlsx');
Lat=table2array(GPP_site(:,3));
Lon=table2array(GPP_site(:,4));
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);

VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
VegType = VegType.VegType1;
VegType1=VegType;

VegType1(find(VegType==2.5)) = 1; %  forest
VegType1(find(VegType==4.5)) = 3; %  Shrubland
VegType1(find(VegType==1.5)) = 5; %  meadow
VegType1(find(VegType==0.5)) = 5; %  Steppe
VegType1(find(VegType==3.5)) = 5; %  Alpine 
VegType1(find(VegType==6.5)) = 7; %  Wetland
VegType1(find(VegType==7.5)) = 11; %  Barrenland
VegType1(find(VegType==5.5)) = 9; %  cropland
cb = [0,100,0; % 1：forest
    0,220,130; % 2: Shrubland
    135,199,98;  %3:  meadow
    %252,206,0; %4：Steppe
    %116,116,3; % 5: Alpine
    50,123,190; % 6: Wetland
    200,200,100;  % cropland    
    240,240,240; % 8：Barrenland   
    ]./255;
m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);


m_pcolor(Plg,Plt,VegType1); 
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3);  
hold on
m_plot(Lon, Lat, 'kp', 'MarkerSize', 5, 'MarkerFaceColor', 'k');

m_grid('xtick',(81:8:105),'ytick',(25:5:39.9),'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','top');%边框

colormap(ha(1),cb);
caxis([0,12]);
h=colorbar('southoutside');
h.Ticks = [1:2:15];
h.TickLabels = {'Forest','Shrubland','Grassland',...
    'Wetland','Cropland','Barren land'};
ax = gca;
axpos = ax.Position;
h.Position(3) = 1*h.Position(3);  
h.Position(2) =0.22;  
set(h,'fontsize',10,'fontname','Times New Roman');
set(gca,'FontSize',10,'fontname','Times New Roman');
text(-0.23,0.75,'(a)','fontsize',10,'fontname','Times New Roman','Color','k')


axes(ha(2)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;

map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
T_mean(isnan(VegType))=nan;
m_pcolor(Plg,Plt,T_mean);  
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3);  
hold on
m_grid('xtick',(81:8:105),'ytick',[],'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','top','yaxislocation','left');%边框

text(-0.23,0.75,'(b)','fontsize',10,'fontname','Times New Roman','Color','k')

load('colorData.mat')
cl=flipud(othercolor('Spectral9',256));
color=cl(40:end,:);

colormap(ha(2),color);
caxis([-15,15]);

h=colorbar('southoutside');
h.Ticks = (-15:10:15);
h.TickLabels = (-15:10:15);

h.Position(3) = 1*h.Position(3);  
h.Position(2) =0.22;  
set(h,'fontsize',10,'fontname','Times New Roman');
set(gca,'FontSize',10,'fontname','Times New Roman');
ylabel(h, 'MAT (\circC)', 'FontName', 'Times New Roman', 'FontSize', 10)



axes(ha(3)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;

map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
pre_mean(isnan(VegType))=nan;
m_pcolor(Plg,Plt,pre_mean);  
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3); 
hold on
m_grid('xtick',(81:8:105),'ytick',[],'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','top','yaxislocation','left');%边框

text(-0.23,0.75,'(c)','fontsize',10,'fontname','Times New Roman','Color','k')
load('colorData.mat')
cl=flipud(othercolor('Spectral9',256));
color=cl(40:end,:);

colormap(ha(3),color);
caxis([0,1500]);

h=colorbar('southoutside');
h.Ticks = (0:500:1500);
h.TickLabels = (0:500:1500);

h.Position(3) = 1*h.Position(3); 
h.Position(2) =0.22;  %axpos;
set(h,'fontsize',10,'fontname','Times New Roman');
set(gca,'FontSize',10,'fontname','Times New Roman');
ylabel(h, 'MAP (mm)', 'FontName', 'Times New Roman', 'FontSize', 10)
exportgraphics(gcf,['E:\GPP-estimate-TP\manuscript\manuscript-revised\figure\Figure1','.png'],'Resolution',500)


%% plot figure2

clear all
close all
Topt=geotiffread(['E:\GPP-estimate-TP\revised\Topt.tif']);

pre=load('E:\GPP-estimate-TP\data\mean annual precipitation.mat');
pre_mean=struct2array(pre);
t_mean=load('E:\GPP-estimate-TP\data\mean annual temperature.mat');
T_mean=struct2array(t_mean);

pre_mean(isnan(Topt))=nan;
T_mean(isnan(Topt))=nan;

tmax=max(T_mean,[],'all')%29.5
tmin=min(T_mean,[],'all')%-12.2790
premax=max(pre_mean,[],'all')
premin=min(pre_mean,[],'all')%5.3848


tmax=15;
tmin=-15;
premax=1500;
premin=0;
score=1;

Stepsize_pre=30;
Stepsize_t=0.5;
ind_TMP = 1;
for i_t=tmin:Stepsize_t:tmax-Stepsize_t 
   ind_AI = 1;
   for i_pre=premin:Stepsize_pre:premax-Stepsize_pre
      ind=find(T_mean>i_t-Stepsize_t & T_mean<i_t+Stepsize_t & pre_mean>i_pre-Stepsize_pre & pre_mean<i_pre+Stepsize_pre ); %lie
       if length(Topt(ind))<50
                hm_ND(ind_TMP,ind_AI) = nanmean(Topt(ind));
                hm_Num(ind_TMP,ind_AI) = length(Topt(ind));
       else
                hm_ND(ind_TMP,ind_AI) = nanmean(Topt(ind));
                hm_Num(ind_TMP,ind_AI) = length(Topt(ind));
       end
            ind_AI  = ind_AI  + 1;
   end
    ind_TMP = ind_TMP+1;
end
hm_ND = flipud(hm_ND');
hm_Num = flipud(hm_Num');
hm_ND(hm_Num<10)=nan;

test=nan*ones(54,64);
test(3:52,3:62)=hm_ND;
test_median=nan*ones(54,64);
for i=3:52
    for j=3:62
        if isnan(test(i,j))
            test_median(i,j)=nan;
        else
            test_=test((i-2):(i+2),(j-2):(j+2));
            test_median(i,j)=nanmedian(test_(:));
        end
    end
end
test_median_=test_median(3:52,3:62);
hm_ND=test_median_;


for i=1:60
    if sum(~isnan(hm_ND(:,i)))<10
        ND_colmean(i,1)=nan;
        ND_colmean_std(i,1)=nan;
    else
        ND_colmean(i,1)=nanmean(hm_ND(:,i));
        ND_colmean_std(i,1)=std(hm_ND(:,i),'omitnan');
    end
end

for i=1:50
    if sum(~isnan(hm_ND(i,:)))<10
        ND_rowmean(i,1)=nan;
        ND_rowmean_std(i,1)=nan;
    else
        ND_rowmean(i,1)=nanmean(hm_ND(i,:));
        ND_rowmean_std(i,1)=std(hm_ND(i,:),'omitnan');
    end
end



%% 上
addpath('E:\GPP-estimate-TP\code\shadedErrorBar-master');
figure(2)
set(gcf,'color','w')
set (gcf,'units','centimeters','Position',[0.5,5,11,11]);
hold on
h1=subplot(2,2,[1 2]);
h1.Position=[0.12 0.855 0.65 0.1];
n=length(ND_colmean);
h1.XLim=[0 n];
s=shadedErrorBar(1:n,ND_colmean,ND_colmean_std,'lineProps','k-','transparent',1,'patchSaturation',0.15);
set(s.edge,'Color','none')
s.mainLine.LineWidth=1;
s.patch.FaceColor=[0.3,0.3,0.3];
s.FontName='Times New Roman'; 
s.FontSize=12;
set(gca,'FontName','Times New Roman','FontSize',10,'XTick',0:20:n,'XTickLabel',[],'YTick',0:10:20,'ylim',[0 20],'box','on','LineWidth',0.8)


YY=ND_colmean;
x1=tmin:0.5:tmax-0.5;
x0=1:n;
x1(isnan(YY))=[];
x0(isnan(YY))=[];
YY(isnan(YY))=[];
XX=[ones(length(x1),1),x1'];
XX0=[ones(length(x1),1),x0'];
[b1,bint1,r1,rint1,stats1]=regress(YY,XX);
[b0,bint0,r0,rint0,stats0]=regress(YY,XX0);
[Correlation,P,RL,RU] = corrcoef(x1,YY);
Pvalue_corrcoef1=P(1,2);
Correlation1=Correlation(1,2);

slope1=b1(2);
B1=b1(1);
Rsq1=stats1(1);
disp(['Correlation1=',num2str(Correlation1)]);
disp(['Pvalue_corrcoef1=',num2str(Pvalue_corrcoef1)]);
disp(['slope1=',num2str(slope1)]);
x1_plot=linspace(9,44,100);
y1_plot=b0(2)*x1_plot+b0(1);
hold on
plot(x1_plot,y1_plot,'--r','LineWidth',1,'Color',[0.77,0.2,0.21])
txt=['{\itR} = ', num2str(round(Correlation(2),2)),' , \itp\rm < 0.01'];
text(32,6,txt,'FontName','Times new Roman','FontSize',10)
%set(gca,'yaxislocation','right')
txt2=['\ity\rm = ',num2str(roundn(slope1,-3)),'\itx\rm + ',num2str(roundn(B1,-3))];
text(1.5,15,txt2,'FontName','Times new Roman','FontSize',10)
ylabel('Topt','FontName','Times new Roman','FontSize',10);
text(56,17.5,'(b)','FontName','Times new Roman','FontSize',10)

hold on 
h3=subplot(2,2,4);
m=length(ND_rowmean)
h3.XLim=[0 m];

h3.FontSize=12;

set(gca,'yaxislocation','left')

% GAI_rowmean(11)=nan;
% GAI_rowmean(47:48)=nan;
s=shadedErrorBar(1:m,ND_rowmean,ND_rowmean_std,'lineProps','k-','transparent',1,'patchSaturation',0.15);
set(s.edge,'Color','none')
s.mainLine.LineWidth=1;
s.patch.FaceColor=[0.3,0.3,0.3];
% set(gca,'FontName','Times New Roman','FontSize',12,'XTick',0:10:m,'XTickLabel',[],'YTick',-0.6:0.3:0.5,'ylim',[roundn(min(GAI_rowmean-GAI_rowmean_std),-1)+0.1 roundn(max(GAI_rowmean+GAI_rowmean_std),-1)-0.1],'box','on','LineWidth',0.8)
% set(gca,'FontName','Times New Roman','FontSize',12,'XTick',0:10:m,'XTickLabel',[],'YTick',13:10:25,'ylim',[roundn(min(GAI_rowmean-GAI_rowmean_std),-1)+0.1 roundn(max(GAI_rowmean+GAI_rowmean_std),-1)-0.1],'box','on','LineWidth',0.8)
set(gca,'FontName','Times New Roman','FontSize',10,'XTick',0:10:m,'XTickLabel',[],'YTick',0:10:20,'ylim',[0 20],'box','on','LineWidth',0.8)
set(gca,'View',[90 90]);
h3.Position=[0.8 0.28 0.1 0.55];
%%%
YY=ND_rowmean;
x1=premax-Stepsize_pre:-Stepsize_pre:premin;
x0=1:m;
x1(isnan(YY))=[];
x0(isnan(YY))=[];
YY(isnan(YY))=[];
XX=[ones(length(x1),1),x1'];
XX0=[ones(length(x1),1),x0'];
[b1,bint1,r1,rint1,stats1]=regress(YY,XX);
[b0,bint0,r0,rint0,stats0]=regress(YY,XX0);
[Correlation,P,RL,RU] = corrcoef(x1,YY);
Pvalue_corrcoef2=P(1,2);
Correlation2=Correlation(1,2);

slope2=b1(2);
B2=b1(1);
Rsq2=stats1(1);
disp(['Correlation2=',num2str(Correlation2)]);
disp(['Pvalue_corrcoef2=',num2str(Pvalue_corrcoef2)]);
disp(['slope2=',num2str(slope2)]);
x1_plot=linspace(9,44,100);
y1_plot=b0(2)*x1_plot+b0(1);
hold on
plot(x1_plot,y1_plot,'--r','LineWidth',1,'Color',[0.77,0.2,0.21])
txt=['{\itR} = ', num2str(round(Correlation2,2)),' , \itp\rm < 0.01'];
text(25,6,txt,'FontName','Times new Roman','FontSize',10,'rotation',-90)%文本位置
txt2=['\ity\rm = ',num2str(roundn(slope2,-3)),'\itx\rm + ',num2str(roundn(B2,-3))];
text(1.5,15,txt2,'FontName','Times new Roman','FontSize',10,'rotation',-90)
ylabel('Topt','FontName','Times new Roman','FontSize',10);
text(1.5,2,'(c)','FontName','Times new Roman','FontSize',10)


hold on
h2=subplot(2,2,3);
h=imagesc(hm_ND);
% set(gca,'YDir','normal')
% caxis([0.8 1.4]);
caxis([0 20]);
% caxis([-0.3 0.3]);
set(h,'alphadata',~isnan(hm_ND))

colormap(flipud(othercolor('Spectral9')));
c=colorbar;
c.Label.String ='Topt';
c.FontSize =10; 
c.FontName='Times new Roman';
c.YTick=(0:10:20);

c.Location='southoutside';


set(get(c,'ylabel'),'String','Topt (\circC)','fontsize',10,'fontname','Times New Roman');
set(h2,'xtick',(0:10:n),'tickdir','in','ytick',(0:10:m),'FontName','Times New Roman','Fontsize',10)
set(h2,'Xticklabel',-15:5:20,'tickdir','in','Yticklabel',1500:-300:0,'FontName','Times New Roman','Fontsize',10)%{450,360,270,180,90,0}
set(h2,'xlim',[0 n],'ylim',[0 m])
set(h2,'LineWidth',0.8);
xlabel('MAT (\circC)','FontName','Times New Roman','FontSize',10)
ylabel('MAP (mm)','FontName','Times New Roman','FontSize',10)
text(1,1.5,'(a)','FontName','Times new Roman','FontSize',10)
box on
grid off
h2.Position=[0.12 0.28 0.65 0.55]; 

axpos = h2.Position;
c.Position(4) = 0.7*c.Position(4); 
h2.Position = axpos;
exportgraphics(gcf,['E:\GPP-estimate-TP\manuscript\revised\Figure3-Topt-climatespace-8day','.png'],'Resolution',500)

 



%% plot figure3
clc
clear all
close all
VegType=load('F:\已做工作\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;

str=["ssp126";"ssp245";"ssp370";"ssp585"];

    for iY=2040:2080
        Topt0=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\TA\TA-seasonmean-',char(str(1)),num2str(iY),'.tif']);
        Topt0(isnan(VegType))=nan;
        Tgs(iY-2039,1)=nanmean(Topt0,'all');
        Tgs_std(iY-2039,1)=nanstd(reshape(Topt0,[],1));
        Topt0=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\TA\TA-seasonmean-',char(str(2)),num2str(iY),'.tif']);
        Topt0(isnan(VegType))=nan;
        Tgs(iY-2039,2)=nanmean(Topt0,'all');
        Tgs_std(iY-2039,2)=nanstd(reshape(Topt0,[],1));
        Topt0=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\TA\TA-seasonmean-',char(str(3)),num2str(iY),'.tif']);
        Topt0(isnan(VegType))=nan;
        Tgs(iY-2039,3)=nanmean(Topt0,'all');
        Tgs_std(iY-2039,3)=nanstd(reshape(Topt0,[],1));
        Topt0=geotiffread(['E:\GPP-estimate-TP\data\CMIP6-校正\TA\TA-seasonmean-',char(str(4)),num2str(iY),'.tif']);
        opt0(isnan(VegType))=nan;
        Tgs(iY-2039,4)=nanmean(Topt0,'all');
        Tgs_std(iY-2039,4)=nanstd(reshape(Topt0,[],1));


        Topt0=geotiffread(['E:\GPP-estimate-TP\result\Topt-future\Topt-',char(str(1)),'-',num2str(iY),'.tif']);
        Topt0(isnan(VegType))=nan;
        Topt(iY-2039,1)=nanmean(Topt0,'all');
        Topt0=geotiffread(['E:\GPP-estimate-TP\result\Topt-future\Topt-',char(str(2)),'-',num2str(iY),'.tif']);
        Topt0(isnan(VegType))=nan;
        Topt(iY-2039,2)=nanmean(Topt0,'all');
        Topt0=geotiffread(['E:\GPP-estimate-TP\result\Topt-future\Topt-',char(str(3)),'-',num2str(iY),'.tif']);
        Topt0(isnan(VegType))=nan;
        Topt(iY-2039,3)=nanmean(Topt0,'all');
        Topt0=geotiffread(['E:\GPP-estimate-TP\result\Topt-future\Topt-',char(str(4)),'-',num2str(iY),'.tif']);
        Topt0(isnan(VegType))=nan;
        Topt(iY-2039,4)=nanmean(Topt0,'all');
        Topt0=geotiffread(['E:\GPP-estimate-TP\result\Topt.tif']);
        Topt0(isnan(VegType))=nan;
        Topthis(iY-2039,1)=nanmean(Topt0,'all');

    end
    
    str=["ssp126";"ssp245";"ssp370";"ssp585"];
    txt3={'(a)';'(b)';'(c)';'(d)'};
 
    nRows = 2; 
    nCols = 2; 

    gap = [0.04, 0.06]; 
    marg_h = [0.1, 0.03]; 
    marg_w = [0.1, 0.03]; 
    

    set (gcf,'units','centimeters','Position',[15,6,15,10]); %[15,6,10,8]
    ha = tight_subplot(nRows, nCols, gap, marg_h, marg_w);


    for s=1:4
        axes(ha(s));
    
        x=2040:2080;
        x=reshape(x,[],1);
        y1=Topt(:,s);%
        y3=Tgs(:,s);%
        y3_std=Tgs_std(:,s);
        N=1; 
        [p, S] = polyfit(x, y1, N);
        [conf_int, delta] = polyconf(p, x, S, 'alpha', 0.05, 'predopt', 'curve');


        mdl = fitlm(x, y1);
        
       
        [t_sorted, idx] = sort(x);  
        [y_pred, y_ci] = predict(mdl, t_sorted);
     
        h1=fill([x; flipud(x)], [conf_int-delta; flipud(conf_int+delta)],...
            'red','FaceAlpha', 0.2,'EdgeColor','none');
        hold on
        [p, S] = polyfit(x, y3, N);
        [conf_int, delta] = polyconf(p, x, S, 'alpha', 0.05, 'predopt', 'curve');
  

        h3=fill([x; flipud(x)], [conf_int-delta; flipud(conf_int+delta)],...
            'black','FaceAlpha', 0.2,'EdgeColor','none');
        hold on
    
        h4=plot(x,y1,'LineWidth', 1.5,'MarkerSize',7.5,'color','red');%,'Marker','^');
        hold on
        h6=plot(x,y3,'LineWidth', 1.5,'MarkerSize',7.5,'color','black');%,'Marker','^');
        hold on
        h5=plot(x,Topthis,'--','LineWidth', 1.5,'MarkerSize',7.5,'color',[0.5 0.5 0.5]);%,'Marker','^');
        X=[ones(size(y1)) x];
        [b,bint,r,rint,stats] = regress(y1,X);
        y11=b(1)+b(2)*x;
        R2=stats(1);
        R2=roundn(R2,-2);
        r2=num2str(R2);
        slopenum=b(2);
        plot(x,y11,'--','color','red','LineWidth', 1.5);
        datain=[(2040:2080)',y1];
        [taub tau h sig Z S sigma Sen n senplot CIlower CIupper D Dall C3 nsigma] = ktaub(datain, 0.05);
        pvalue=roundn(sig,-4)
        trend=roundn(Sen,-4)
        disp(['Pvalue_corrcoef2=',num2str(pvalue)]);
    
        xmim=2040;xmax=2080;ymin=2;ymax=14;
        if s==1
            txt0={['Trend = ', sprintf('%.3f', trend),' \circC y^{-1}'];['\itp\rm < 0.01']};
        else
            txt0={['Trend = ', sprintf('%.3f', trend),' \circC y^{-1}'];['\itp\rm < 0.01']};
        end
        text(2041,ymax-(ymax-ymin)*0.18,txt0,'Color','red','FontName','Times new Roman','FontSize',10)%文本位置
        hold on
     
        X=[ones(size(y3)) x];
        [b,bint,r,rint,stats] = regress(y3,X);
        y33=b(1)+b(2)*x;
        R2=stats(1);
        R2=roundn(R2,-2);
        r2=num2str(R2);
        slopenum=b(2);
        plot(x,y33,'--','color','black','LineWidth', 1.5);
        datain=[(2040:2080)',y3];
        [taub tau h sig Z S sigma Sen n senplot CIlower CIupper D Dall C3 nsigma] = ktaub(datain, 0.05);
        pvalue=roundn(sig,-3)
        trend=roundn(Sen,-3)
        disp(['Pvalue_corrcoef2=',num2str(pvalue)]);
        axis([2040 2080 2 14]);
        if s==1
            txt0={['Trend = ',sprintf('%.3f', trend),' \circC y^{-1}'];['\itp\rm < 0.01']};
        else
            txt0={['Trend = ',sprintf('%.3f', trend),' \circC y^{-1}'];['\itp\rm < 0.01']};
        end
        text(2041,ymax-(ymax-ymin)*0.85,txt0,'Color','black','FontName','Times new Roman','FontSize',10)
        hold on
        
        yticks(2:3:14);
        if s==1 | s==2
             xlabel('','FontName','Times New Roman','FontSize',10)
             xticklabels('');
        else
             xlabel('Year','FontName','Times New Roman','FontSize',10)
        end
        if s==2 | s==4 
             ylabel('','FontSize',10);
             yticklabels('');
        else
             ylabel('Temperature (\circC)','FontSize',10);
             yticklabels(2:3:14);
        end
        text(2041,ymax-(ymax-ymin)*0.06,txt3(s),'FontName','Times new Roman','FontSize',10)
     
        set(gca,'FontName','Times New Roman','FontSize',10,'LineWidth',1.3)
        grid on
        box off
    end
exportgraphics(gcf,['E:\GPP-estimate-TP\figure\Figure-Tgs-ToptFutureSeries','.png'],'Resolution',300);


%% plot figure4
clc
clear all
close alla
data=readtable(['E:\GPP-estimate-TP\figure2\Validation-Topt.csv']);
gpp_real=table2array(data(:,1));
gpp_pre=table2array(data(:,2));

data=readtable(['E:\GPP-estimate-TP\figure2\Validation-noTopt.csv']);
gpp_real2=table2array(data(:,1));
gpp_pre2=table2array(data(:,2));

nRows = 1; 
nCols = 2; 
gap = [0.04, 0.04]; 
marg_h = [0.1, 0.03]; 
marg_w = [0.1, 0.03]; 

set (gcf,'units','centimeters','Position',[15,6,13.5,7.5]); %[15,6,10,8]
ha = tight_subplot(nRows, nCols, gap, marg_h, marg_w);

axes(ha(1)); 
scatter(gpp_real,gpp_pre,150,'black','.');
hold on
axis square; 
x=gpp_real;
y=gpp_pre;
X0=[ones(size(y)) x];
[b,bint,r,rint,stats] = regress(y,X0);
y2=b(1)+b(2)*x;
plot(x,y2,'Linewidth', 1.5,'color','black');
plot([0 20],[0 20],'Linewidth',1.5,'linestyle','--','color',[0.5 0.5 0.5]);
hold on
box on
txtx=['\fontname{Times New Roman}Observed GPP ','\fontname{Times New Roman} (g C m^{-2} d^{-1})'];
txty=['\fontname{Times New Roman}Estimate GPP ','\fontname{Times New Roman} (g C m^{-2} d^{-1})'];
xlabel(txtx,'FontName','Times new Roman','FontSize',10);
ylabel(txty,'FontName','Times new Roman','FontSize',10);
set(gca,'FontName','Times new Roman','FontSize',10,'XTick',0:5:25,'xlim',[0 15],'YTick',0:5:20,'ylim',[0 15],'LineWidth',1.3);

grid on
box off
    
R = corrcoef(gpp_real,gpp_pre)
R2=roundn(R(1,2)^2,-3);
RMSE=roundn(sqrt((sum((gpp_real-gpp_pre).^2)/length(gpp_real))),-3);
ME=roundn((sum(gpp_pre-gpp_real))./length(gpp_real),-3);

txt1=['{\itR}^{2} = ',num2str(R2)];
text(1,14,txt1,'FontName','Times new Roman','FontSize',10)
txt2=['ME = ',num2str(ME),' g C m^{-2} d^{-1}'];
text(1,12.9,txt2,'FontName','Times new Roman','FontSize',10)
txt3=['RMSE = ',num2str(RMSE),' g C m^{-2} d^{-1}'];
text(1,11.8,txt3,'FontName','Times new Roman','FontSize',10)
text(13,14.5,'(a)','FontName','Times new Roman','FontSize',10)

axes(ha(2)); 
scatter(gpp_real2,gpp_pre2,150,'black','.');
hold on
axis square; 
x=gpp_real2;
y=gpp_pre2;
X0=[ones(size(y)) x];
[b,bint,r,rint,stats] = regress(y,X0);
y2=b(1)+b(2)*x;
plot(x,y2,'Linewidth', 1.5,'color','black');
plot([0 20],[0 20],'Linewidth',1.5,'linestyle','--','color',[0.5 0.5 0.5]);
hold on
box on
txtx=['\fontname{Times New Roman} Observed GPP','\fontname{Times New Roman} (g C m^{-2} d^{-1})'];
txty=['\fontname{Times New Roman}GPP estimate','\fontname{Times New Roman} (g C m^{-2} d^{-1})'];
xlabel(txtx,'FontName','Times new Roman','FontSize',10);
ylabel('','FontName','Times new Roman','FontSize',10);
set(gca,'FontName','Times new Roman','FontSize',10,'XTick',0:5:25,'xlim',[0 15],'YTick',0:5:20,'ylim',[0 15],'LineWidth',1.3);

grid on
box off
    
R = corrcoef(gpp_real2,gpp_pre2)
R2=roundn(R(1,2)^2,-3);
RMSE=roundn(sqrt((sum((gpp_real2-gpp_pre2).^2)/length(gpp_real2))),-3);
ME=roundn((sum(gpp_pre2-gpp_real2))./length(gpp_real2),-3);

txt1=['{\itR}^{2} = ',num2str(R2)];
text(1,14,txt1,'FontName','Times new Roman','FontSize',10)
txt2=['ME = ',num2str(ME),' g C m^{-2} d^{-1}'];
text(1,12.9,txt2,'FontName','Times new Roman','FontSize',10)
txt3=['RMSE = ',num2str(RMSE),' g C m^{-2} d^{-1}'];
text(1,11.8,txt3,'FontName','Times new Roman','FontSize',10)
text(13,14.5,'(b)','FontName','Times new Roman','FontSize',10)

exportgraphics(gcf,['E:\GPP-estimate-TP\manuscript\revised\Figure3-Validation','.png'],'Resolution',500);


%% plot figure5
clear all
close all
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\GPP-with-Topt-re\GPP-seasonmean-mutiyear-with-Topt.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\GPP-without-Topt-re\GPP-seasonmean-mutiyear-without-Topt.tif']);
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;
GPP=GPP2-GPP1;
GPP1(isnan(VegType))=nan;
GPP2(isnan(VegType))=nan;

GPP(isnan(VegType))=nan;

GPPDN=GPP./GPP1*100;
GPPDN(GPPDN==Inf)=nan;
GPPDNmin=prctile(reshape(GPPDN,[],1), 1);   
GPPDNmax=prctile(reshape(GPPDN,[],1), 99);
GPPDN(GPPDN<GPPDNmin)=nan;
GPPDN(GPPDN>GPPDNmax)=nan;
nanmean(GPPDN,'all')
nanstd(reshape(GPPDN,[],1))
addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');
figure(1)
set(gcf,'color','w')
set (gcf,'units','centimeters','Position',[15,6,13.5,7.3]);
m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP);  
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3); 
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9),'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',9,'fontname','Times New Roman','xaxislocation','top');%边框
text(-0.23,0.75,'(a)','fontsize',9,'fontname','Times New Roman','Color','k')
color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.4,0.4]);
h=colorbar('eastoutside');
% h.Ticks = [0:10:20];
set(h,'FontName','Times new Roman','FontSize',9);
set(get(h,'ylabel'),'string','GPP_{diff} (g C m^{-2} d^{-1})','FontName','Times New Roman','FontSize',9);
ax = gca;
axpos = ax.Position;
h.Position(3) = 0.8*h.Position(3); 
ax.Position = axpos;
set(h,'fontsize',10,'fontname','Times New Roman');

Axes1=axes('Position',[0.2 0.22 0.13 0.16],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
xvalue=(-0.4:0.04:0.4); 
SL(SL<-0.4|SL>0.4)=[];
pre_posi=length(SL(SL>0))/length(SL(~isnan(SL)))*100;
pre_neg=length(SL(SL<0))/length(SL(~isnan(SL)))*100;

[counts,~]=hist(SL,xvalue);

h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);

idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.4 0.4])
set(gca,'xtick',([-0.4:0.4:0.4]),'xticklabels','','tickdir','out','ytick',(0:10:30),'FontName','Times New Roman','Fontsize',8)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8)
text(-0.35,22,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8,'Color',[0.02,0.44,0.69])
text(0.10,22,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8,'Color',[0.79,0,0.13])

set(Axes1,'color','none')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
box off 
exportgraphics(gcf,['E:\GPP-estimate-TP\manuscript\manuscript-revised\figure\Figure5-GPPdifference','.png'],'Resolution',300);


clear all
close all
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\GPP-with-Topt-re\GPP-seasonmean-mutiyear-with-Topt.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\GPP-without-Topt-re\GPP-seasonmean-mutiyear-without-Topt.tif']);
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;
GPP=GPP2-GPP1;
GPP(isnan(VegType))=nan;
Topt=GPP;
pre=load('F:\GPP-estimate-TP\data\mean annual precipitation.mat');
pre_mean=struct2array(pre);
t_mean=load('F:\GPP-estimate-TP\data\mean annual temperature.mat');  %
T_mean=struct2array(t_mean);
pre_mean(isnan(GPP))=nan;
T_mean(isnan(GPP))=nan;

tmax=max(T_mean,[],'all')%29.5
tmin=min(T_mean,[],'all')%-12.2790
premax=max(pre_mean,[],'all')
premin=min(pre_mean,[],'all')%5.3848

tmax=15;
tmin=-15;
premax=1500;
premin=0;
score=1;

num=1;
Stepsize_pre=50;
Stepsize_t=1;
ind_TMP = 1;
for i_t=tmin:Stepsize_t:tmax
   ind_AI = 1;
   for i_pre=premin:Stepsize_pre:premax
      ind=find(T_mean>i_t-Stepsize_t & T_mean<i_t+Stepsize_t & pre_mean>i_pre-Stepsize_pre & pre_mean<i_pre+Stepsize_pre ); %lie
       if length(Topt(ind))<50
                hm_ND(ind_TMP,ind_AI) = nanmean(Topt(ind));
                hm_Num(ind_TMP,ind_AI) = length(Topt(ind));
       else
                hm_ND(ind_TMP,ind_AI) = nanmean(Topt(ind));
                hm_Num(ind_TMP,ind_AI) = length(Topt(ind));
       end
            ind_AI  = ind_AI  + 1;
   end
    ind_TMP = ind_TMP+1;
end
hm_ND = flipud(hm_ND');
hm_Num = flipud(hm_Num');
hm_ND(hm_Num<20)=nan;
test=nan*ones(35,35);
test(3:33,3:33)=hm_ND;
test_median=nan*ones(35,35);
for i=3:32
    for j=3:32
        if isnan(test(i,j))
            test_median(i,j)=nan;
        else
            test_=test((i-2):(i+2),(j-2):(j+2));
            test_median(i,j)=nanmedian(test_(:));
        end
    end
end
test_median_=test_median(3:33,3:33);
hm_ND=test_median_;
for i=1:31
    if sum(~isnan(hm_ND(:,i)))<3
        ND_colmean(i,1)=nan;
        ND_colmean_std(i,1)=nan;
    else
        ND_colmean(i,1)=nanmean(hm_ND(:,i));
        ND_colmean_std(i,1)=std(hm_ND(:,i),'omitnan');
    end
end

for i=1:31
    if sum(~isnan(hm_ND(i,:)))<3
        ND_rowmean(i,1)=nan;
        ND_rowmean_std(i,1)=nan;
    else
        ND_rowmean(i,1)=nanmean(hm_ND(i,:));
        ND_rowmean_std(i,1)=std(hm_ND(i,:),'omitnan');
    end
end


%% 上
addpath('E:\GPP-estimate-TP\code\shadedErrorBar-master');
figure(2)
set(gcf,'color','w')
set (gcf,'units','centimeters','Position',[0.5,5,9,9]);
hold on
h1=subplot(2,2,[1 2]);
h1.Position=[0.15 0.855 0.5 0.1];

n=length(ND_colmean);
h1.XLim=[0 n];
s=shadedErrorBar(1:n,ND_colmean,ND_colmean_std,'lineProps','k-','transparent',1,'patchSaturation',0.15);
set(s.edge,'Color','none')
s.mainLine.LineWidth=1;
s.patch.FaceColor=[0.3,0.3,0.3];
s.FontName='Times New Roman'; 
s.FontSize=12;
set(gca,'FontName','Times New Roman','FontSize',10,'XTick',0:10:n,'XTickLabel',[],'YTick',-0.4:0.4:0.4,'ylim',[-0.4 0.4],'xlim',[0 21],'box','on','LineWidth',0.8)

YY=ND_colmean;
x1=tmin:1:tmax;
x0=1:n;
x1(isnan(YY'))=[];
x0(isnan(YY'))=[];
YY(isnan(YY'))=[];
XX=[ones(length(x1),1),x1'];
XX0=[ones(length(x1),1),x0'];
[b1,bint1,r1,rint1,stats1]=regress(YY,XX);
[b0,bint0,r0,rint0,stats0]=regress(YY,XX0);
[Correlation,P,RL,RU] = corrcoef(x1,YY);
Pvalue_corrcoef1=P(1,2);
Correlation1=Correlation(1,2);

slope1=b1(2);
B1=b1(1);
Rsq1=stats1(1);
disp(['Correlation1=',num2str(Correlation1)]);
disp(['Pvalue_corrcoef1=',num2str(Pvalue_corrcoef1)]);
disp(['slope1=',num2str(slope1)]);
x1_plot=linspace(0,31,100);
y1_plot=b0(2)*x1_plot+b0(1);
hold on
plot(x1_plot,y1_plot,'--r','LineWidth',1,'Color',[0.77,0.2,0.21])
txt=['{\itR} = ', sprintf('%.2f', Correlation1),', \itp\rm < 0.01'];
text(11,-0.2,txt,'FontName','Times new Roman','FontSize',8)
txt2=['\ity\rm = ',num2str(roundn(slope1,-3)),'\itx\rm - ',num2str(abs(roundn(B1,-3)))];
text(2.5,0.18,txt2,'FontName','Times new Roman','FontSize',8)
ylabel('GPP_{diff}','FontName','Times new Roman','FontSize',8);
text(0.5,0.21,'(c)','FontName','Times new Roman','FontSize',8)
%% 右
hold on 
h3=subplot(2,2,4);


h3.Position=[0.685 0.40 0.1 0.42];
m=length(ND_rowmean)
h3.XLim=[0 m];

h3.FontSize=12;

set(gca,'yaxislocation','left')


s=shadedErrorBar(1:m,ND_rowmean,ND_rowmean_std,'lineProps','k-','transparent',1,'patchSaturation',0.15);
set(s.edge,'Color','none')
s.mainLine.LineWidth=1;
s.patch.FaceColor=[0.3,0.3,0.3];
set(gca,'FontName','Times New Roman','FontSize',10,'XTick',0:10:m,'XTickLabel',[],'YTick',-0.4:0.4:0.4,'ylim',[-0.4 0.4],'xlim',[0 31],'box','on','LineWidth',0.8)
set(gca,'View',[90 90]);

YY=ND_rowmean;
x1=premin:Stepsize_pre:premax;
x1=fliplr(x1);
x0=1:m;
x1(isnan(YY))=[];
x0(isnan(YY))=[];
YY(isnan(YY))=[];
XX=[ones(length(x1),1),x1'];
XX0=[ones(length(x1),1),x0'];
[b1,bint1,r1,rint1,stats1]=regress(YY,XX);
[b0,bint0,r0,rint0,stats0]=regress(YY,XX0);
[Correlation,P,RL,RU] = corrcoef(x1,YY);
Pvalue_corrcoef2=P(1,2);
Correlation2=Correlation(1,2);

slope2=b1(2);
B2=b1(1);
Rsq2=stats1(1);
disp(['Correlation2=',num2str(Correlation2)]);
disp(['Pvalue_corrcoef2=',num2str(Pvalue_corrcoef2)]);
disp(['slope2=',num2str(slope2)]);
x1_plot=linspace(9,44,100);
y1_plot=b0(2)*x1_plot+b0(1);
hold on
plot(x1_plot,y1_plot,'--r','LineWidth',1,'Color',[0.77,0.2,0.21])
txt=['{\itR} = ', num2str(round(Correlation2,2)),' , \itp\rm < 0.01'];
text(10,-0.18,txt,'FontName','Times new Roman','FontSize',8,'rotation',-90)%文本位置
txt2=['\ity\rm = ',num2str(roundn(b0(2),-3)),'\itx\rm - ',num2str(abs(roundn(b0(1),-3)))];
text(3,0.18,txt2,'FontName','Times new Roman','FontSize',8,'rotation',-90)

ylabel('GPP_{diff}','FontName','Times new Roman','FontSize',8);
text(1,-0.3,'(d)','FontName','Times new Roman','FontSize',8)

hold on
h2=subplot(2,2,3);

h2.Position=[0.15 0.4 0.5 0.42];
h=imagesc(hm_ND);

caxis([-0.4 0.4]);

set(h,'alphadata',~isnan(hm_ND))
colormap(flipud(othercolor('RdBu8')));


set(h2,'xtick',(0.5:10:n),'tickdir','in','ytick',(0:10:m),'FontName','Times New Roman','Fontsize',10)
set(h2,'Xticklabel',-15:10:15,'tickdir','in','Yticklabel',1500:-300:0,'FontName','Times New Roman','Fontsize',8)%{450,360,270,180,90,0}
set(h2,'xlim',[0 n],'ylim',[0 m])
set(h2,'LineWidth',0.8);
xlabel('MAT (\circC)','FontName','Times New Roman','FontSize',8)
ylabel('MAP (mm)','FontName','Times New Roman','FontSize',8)
box on
grid off
text(0.5,1,'(b)','FontName','Times new Roman','FontSize',8)

%% plot figure6
clear all
close all
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-history-with-Topt-trend.tif']);
pvalue=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-history-with-Topt-pvalue.tif']);

GPP2=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-history-without-Topt-trend.tif']);
pvalue=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-history-without-Topt-pvalue.tif']);

GPP=GPP2-GPP1;
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;

GPP(isnan(VegType))=nan;

GPPDN=GPP./GPP1*100;
GPPDN(GPPDN==Inf)=nan;
GPPDNmin=prctile(reshape(GPPDN,[],1), 1);   
GPPDNmax=prctile(reshape(GPPDN,[],1), 99);
GPPDN(GPPDN<GPPDNmin)=nan;
GPPDN(GPPDN>GPPDNmax)=nan;
nanmean(GPPDN,'all')
nanstd(reshape(GPPDN,[],1))
addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');
figure(1)
set(gcf,'color','w')
set (gcf,'units','centimeters','Position',[15,6,13.5,7.3]);
m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP); 
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3);  
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9),'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','top');%边框
color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.005,0.005]);
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
text(-0.17,0.73,[sprintf('%.4f',GPP_mean),'±',sprintf('%.4f',GPP_std)],'fontsize',10,'fontname','Times New Roman','Color','k')

h=colorbar('eastoutside');
h.Ticks = [-0.005:0.005:0.005];
h.TickLabels={'-0.005','0','0.005'};
set(h,'FontName','Times new Roman','FontSize',10);
set(get(h,'ylabel'),'string','GPP trend_{diff} (g C m^{-2} d^{-1} y^{-1})','FontName','Times New Roman','FontSize',10);
ax = gca;
axpos = ax.Position;
h.Position(3) = 0.8*h.Position(3);  
ax.Position = axpos;
set(h,'fontsize',10,'fontname','Times New Roman');

Axes1=axes('Position',[0.2 0.22 0.13 0.16],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];

SL0=SL;
xvalue=(-0.005:0.0005:0.005); 
SL(SL<-0.005|SL>0.005)=[];
pre_posi=length(SL0(SL0>0))/length(SL0(~isnan(SL0)))*100;
pre_neg=length(SL0(SL0<0))/length(SL0(~isnan(SL0)))*100;

[counts,~]=hist(SL,xvalue);

h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);
idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.005 0.005])
set(gca,'xtick',([-0.005:0.005:0.005]),'xticklabels','','tickdir','out','ytick',(0:10:20),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)
text(-0.0045,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.0001,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])
set(Axes1,'color','none')
box off 

%% plot figure7
nRows = 2; 
nCols = 2; 

gap = [0.005, 0.01];
marg_h = [0.03, 0.03]; 
marg_w = [0.05, 0.13]; 


set (gcf,'units','centimeters','Position',[15,6,22,11]); %[15,6,10,8]
ha = tight_subplot(nRows, nCols, gap, marg_h, marg_w);

axes(ha(1)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\GPP-Future-with-Topt-re\GPP-seasonmean-mutiyear-with-Topt-ssp126.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\GPP-Future-without-Topt-re\GPP-seasonmean-mutiyear-with-Topt-ssp126.tif']);
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;
GPP=GPP2-GPP1;
GPP(isnan(VegType))=nan;
GPP2(isnan(VegType))=nan;
GPPDN=GPP./GPP1*100;
GPPDN(GPPDN==Inf)=nan;
nanmean(GPPDN,'all')
nanstd(reshape(GPPDN,[],1))

addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');

m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP);  
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3);  
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9),'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','top','yaxislocation','left');%边框
text(-0.23,0.75,'(a)','fontsize',10,'fontname','Times New Roman','Color','k')

color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.4,0.4]);

subplot_pos = get(ha(1), 'Position');  

inset_left = subplot_pos(1) + subplot_pos(3)*0.1;
inset_bottom = subplot_pos(2) + subplot_pos(4)*0.13;
inset_width = subplot_pos(3)*0.2;
inset_height = subplot_pos(4)*0.2;

Axes1=axes('Position',[inset_left, inset_bottom, inset_width, inset_height],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
xvalue=(-0.4:0.04:0.4);
SL(SL<-0.4|SL>0.4)=[];
pre_posi=length(SL(SL>0))/length(SL(~isnan(SL)))*100;
pre_neg=length(SL(SL<0))/length(SL(~isnan(SL)))*100;

[counts,~]=hist(SL,xvalue);
h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);
idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.4 0.4])
set(gca,'xtick',([-0.4:0.4:0.4]),'xticklabels','','tickdir','out','ytick',(0:15:30),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)
text(-0.39,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.01,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])

set(Axes1,'color','none')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
box off 


axes(ha(2)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\GPP-Future-with-Topt-re\GPP-seasonmean-mutiyear-with-Topt-ssp245.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\GPP-Future-without-Topt-re\GPP-seasonmean-mutiyear-with-Topt-ssp245.tif']);
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;
GPP=GPP2-GPP1;
GPP(isnan(VegType))=nan;
GPP2(isnan(VegType))=nan;
GPPDN=GPP./GPP1*100;
GPPDN(GPPDN==Inf)=nan;
nanmean(GPPDN,'all')
nanstd(reshape(GPPDN,[],1))
addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');

m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP);  
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3);  
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9), 'yticklabels', [],'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','top','yaxislocation','left');%边框
text(-0.23,0.75,'(b)','fontsize',10,'fontname','Times New Roman','Color','k')

color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.4,0.4]);

subplot_pos = get(ha(2), 'Position');  

inset_left = subplot_pos(1) + subplot_pos(3)*0.1;
inset_bottom = subplot_pos(2) + subplot_pos(4)*0.13;
inset_width = subplot_pos(3)*0.2;
inset_height = subplot_pos(4)*0.2;

Axes1=axes('Position',[inset_left, inset_bottom, inset_width, inset_height],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
xvalue=(-0.4:0.04:0.4);
SL(SL<-0.4|SL>0.4)=[];
pre_posi=length(SL(SL>0))/length(SL(~isnan(SL)))*100;
pre_neg=length(SL(SL<0))/length(SL(~isnan(SL)))*100;

[counts,~]=hist(SL,xvalue);

h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);

idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.4 0.4])
set(gca,'xtick',([-0.4:0.4:0.4]),'xticklabels','','tickdir','out','ytick',(0:15:30),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)
text(-0.39,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.01,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])

set(Axes1,'color','none')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
box off


axes(ha(3)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\GPP-Future-with-Topt-re\GPP-seasonmean-mutiyear-with-Topt-ssp370.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\GPP-Future-without-Topt-re\GPP-seasonmean-mutiyear-with-Topt-ssp370.tif']);
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;
GPP=GPP2-GPP1;
GPP(isnan(VegType))=nan;
GPP2(isnan(VegType))=nan;
GPPDN=GPP./GPP1*100;
GPPDN(GPPDN==Inf)=nan;
nanmean(GPPDN,'all')
nanstd(reshape(GPPDN,[],1))
addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');

m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP); 
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3);  
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9), 'xticklabels', [],'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','bottom','yaxislocation','left');%边框
text(-0.23,0.75,'(c)','fontsize',10,'fontname','Times New Roman','Color','k')

color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.4,0.4]);

subplot_pos = get(ha(3), 'Position');  % [left bottom width height]

inset_left = subplot_pos(1) + subplot_pos(3)*0.1;
inset_bottom = subplot_pos(2) + subplot_pos(4)*0.13;
inset_width = subplot_pos(3)*0.2;
inset_height = subplot_pos(4)*0.2;


Axes1=axes('Position',[inset_left, inset_bottom, inset_width, inset_height],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
xvalue=(-0.4:0.04:0.4); 
SL(SL<-0.4|SL>0.4)=[];
pre_posi=length(SL(SL>0))/length(SL(~isnan(SL)))*100;
pre_neg=length(SL(SL<0))/length(SL(~isnan(SL)))*100;

[counts,~]=hist(SL,xvalue);

h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);
idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.4 0.4])
set(gca,'xtick',([-0.4:0.4:0.4]),'xticklabels','','tickdir','out','ytick',(0:15:30),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)
text(-0.39,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.01,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])

set(Axes1,'color','none')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
box off 


axes(ha(4)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\GPP-Future-with-Topt-re\GPP-seasonmean-mutiyear-with-Topt-ssp585.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\GPP-Future-without-Topt-re\GPP-seasonmean-mutiyear-with-Topt-ssp585.tif']);
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;
GPP=GPP2-GPP1;
GPP(isnan(VegType))=nan;
GPP2(isnan(VegType))=nan;
GPPDN=GPP./GPP1*100;
GPPDN(GPPDN==Inf)=nan;
nanmean(GPPDN,'all')
nanstd(reshape(GPPDN,[],1))
addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');

m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP); 
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3); 
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9), 'xticklabels', [], 'yticklabels', [],'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','bottom','yaxislocation','left');%边框
text(-0.23,0.75,'(d)','fontsize',10,'fontname','Times New Roman','Color','k')

color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.4,0.4]);

subplot_pos = get(ha(4), 'Position');  

inset_left = subplot_pos(1) + subplot_pos(3)*0.1;
inset_bottom = subplot_pos(2) + subplot_pos(4)*0.13;
inset_width = subplot_pos(3)*0.2;
inset_height = subplot_pos(4)*0.2;

Axes1=axes('Position',[inset_left, inset_bottom, inset_width, inset_height],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
xvalue=(-0.4:0.04:0.4); 
SL(SL<-0.4|SL>0.4)=[];
pre_posi=length(SL(SL>0))/length(SL(~isnan(SL)))*100;
pre_neg=length(SL(SL<0))/length(SL(~isnan(SL)))*100;

[counts,~]=hist(SL,xvalue);

h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);

idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.4 0.4])
set(gca,'xtick',([-0.4:0.4:0.4]),'xticklabels','','tickdir','out','ytick',(0:15:30),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)
text(-0.39,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.01,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])

set(Axes1,'color','none')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
box off 

caxis([-0.4,0.4]);

subplot_pos1 = get(ha(2), 'Position'); 
cb1 = colorbar('Position', ...
    [subplot_pos1(1)+subplot_pos1(3)+0.01, subplot_pos1(2)+0.017, 0.02, subplot_pos1(4)*0.93]); % [left, bottom, width, height]
set(cb1, 'Ticks', [-0.4:0.4:0.4], 'FontName', 'Times New Roman', 'FontSize', 10)

ylabel(cb1, 'GPP_{diff} (g C m^{-2} d^{-1})', 'FontName', 'Times New Roman', 'FontSize', 10)


subplot_pos2 = get(ha(4), 'Position');
cb2 = colorbar('Position', ...
    [subplot_pos2(1)+subplot_pos2(3)+0.01, subplot_pos2(2)+0.017, 0.02, subplot_pos2(4)*0.93]); % [left, bottom, width, height]
set(cb2, 'Ticks', [-0.4:0.4:0.4], 'FontName', 'Times New Roman', 'FontSize', 10)
ylabel(cb2, 'GPP_{diff} (g C m^{-2} d^{-1})', 'FontName', 'Times New Roman', 'FontSize', 10)

%% plot figure8
clear all
close all
nRows = 2; 
nCols = 2; 

gap = [0.005, 0.01]; 
marg_h = [0.03, 0.03]; 
marg_w = [0.05, 0.13];


set (gcf,'units','centimeters','Position',[15,6,22,11]); 
ha = tight_subplot(nRows, nCols, gap, marg_h, marg_w);

axes(ha(1)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-Future-with-Topt-trend-ssp126.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-Future-without-Topt-trend-ssp126.tif']);
GPP=GPP2-GPP1;
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;

GPP(isnan(VegType))=nan;

addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');

m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP); 
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3);  
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9),'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','top','yaxislocation','left');%边框
text(-0.23,0.75,'(a)','fontsize',10,'fontname','Times New Roman','Color','k')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
text(-0.17,0.73,[sprintf('%.4f',GPP_mean),'±',sprintf('%.4f',GPP_std)],'fontsize',10,'fontname','Times New Roman','Color','k')

color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.005,0.005]);
subplot_pos = get(ha(1), 'Position'); 

inset_left = subplot_pos(1) + subplot_pos(3)*0.1;
inset_bottom = subplot_pos(2) + subplot_pos(4)*0.13;
inset_width = subplot_pos(3)*0.2;
inset_height = subplot_pos(4)*0.2;


Axes1=axes('Position',[inset_left, inset_bottom, inset_width, inset_height],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
SL0=SL;
xvalue=(-0.005:0.0005:0.005); %% attention! 
SL(SL<-0.005|SL>0.005)=[];
pre_posi=length(SL0(SL0>0))/length(SL0(~isnan(SL0)))*100;
pre_neg=length(SL0(SL0<0))/length(SL0(~isnan(SL0)))*100;


[counts,~]=hist(SL,xvalue);

h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);

idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.005 0.005])
set(gca,'xtick',([-0.005:0.005:0.005]),'xticklabels','','tickdir','out','ytick',(0:15:30),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)
text(-0.0045,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.0001,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])
set(Axes1,'color','none')


box off 



axes(ha(2)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-Future-with-Topt-trend-ssp245.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-Future-without-Topt-trend-ssp245.tif']);
GPP=GPP2-GPP1;
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;

GPP(isnan(VegType))=nan;

addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');

m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP); 
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3);  
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9), 'yticklabels', [],'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','top','yaxislocation','left');%边框
text(-0.23,0.75,'(b)','fontsize',10,'fontname','Times New Roman','Color','k')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
text(-0.17,0.73,[sprintf('%.4f',GPP_mean),'±',sprintf('%.4f',GPP_std)],'fontsize',10,'fontname','Times New Roman','Color','k')


color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.005,0.005]);
subplot_pos = get(ha(2), 'Position');  

inset_left = subplot_pos(1) + subplot_pos(3)*0.1;
inset_bottom = subplot_pos(2) + subplot_pos(4)*0.13;
inset_width = subplot_pos(3)*0.2;
inset_height = subplot_pos(4)*0.2;

Axes1=axes('Position',[inset_left, inset_bottom, inset_width, inset_height],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
SL0=SL;
xvalue=(-0.005:0.0005:0.005); %% attention! 
SL(SL<-0.005|SL>0.005)=[];
pre_posi=length(SL(SL>0))/length(SL0(~isnan(SL0)))*100;
pre_neg=length(SL(SL<0))/length(SL0(~isnan(SL0)))*100;

[counts,~]=hist(SL,xvalue);
h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);

idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.005 0.005])
set(gca,'xtick',([-0.005:0.005:0.005]),'xticklabels','','tickdir','out','ytick',(0:15:30),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)


text(-0.0045,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.0001,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])

set(Axes1,'color','none')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
box off

axes(ha(3)); 
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-Future-with-Topt-trend-ssp370.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-Future-without-Topt-trend-ssp370.tif']);
GPP=GPP2-GPP1;
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;

GPP(isnan(VegType))=nan;

addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');

m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP);  
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3); 
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9), 'xticklabels', [],'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','bottom','yaxislocation','left');%边框
text(-0.23,0.75,'(c)','fontsize',10,'fontname','Times New Roman','Color','k')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
text(-0.17,0.73,[sprintf('%.4f',GPP_mean),'±',sprintf('%.4f',GPP_std)],'fontsize',10,'fontname','Times New Roman','Color','k')


color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.005,0.005]);

subplot_pos = get(ha(3), 'Position'); 

inset_left = subplot_pos(1) + subplot_pos(3)*0.1;
inset_bottom = subplot_pos(2) + subplot_pos(4)*0.13;
inset_width = subplot_pos(3)*0.2;
inset_height = subplot_pos(4)*0.2;

Axes1=axes('Position',[inset_left, inset_bottom, inset_width, inset_height],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
SL0=SL;
xvalue=(-0.005:0.0005:0.005); 
SL(SL<-0.005|SL>0.005)=[];
pre_posi=length(SL0(SL0>0))/length(SL0(~isnan(SL0)))*100;
pre_neg=length(SL0(SL0<0))/length(SL0(~isnan(SL0)))*100;

[counts,~]=hist(SL,xvalue);
h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);

idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.005 0.005])
set(gca,'xtick',([-0.005:0.005:0.005]),'xticklabels','','tickdir','out','ytick',(0:15:30),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)



text(-0.0045,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.0001,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])
set(Axes1,'color','none')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
box off 


axes(ha(4));
VegType=load('E:\GPP-estimate-TP\data\Landcover\Vegtype_0.05.mat');
GPP1=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-Future-with-Topt-trend-ssp585.tif']);
GPP2=geotiffread(['E:\GPP-estimate-TP\result\Trend-re\GPP-Future-without-Topt-trend-ssp585.tif']);
GPP=GPP2-GPP1;
VegType = VegType.VegType1;
VegType=double(VegType);
VegType(~ismember(VegType, [0.5, 1.5, 3.5])) = nan;

GPP(isnan(VegType))=nan;

addpath('E:\GPP-estimate-TP\code\color');
map = shaperead('E:\TP_shape\boundry\Tibet\TibetWGS84.shp');
lon_Range=(72.925:0.05:104.975);
lat_Range=(39.975:-0.05:25.725);
[Plg,Plt]=meshgrid(lon_Range,lat_Range);
addpath('E:\GPP-estimate-TP\code\m_map');

m_proj('Mercator','lon',[73,104.9],'lat',[25.75,40.1]);
m_pcolor(Plg,Plt,GPP);  
hold on
m_plot(map(:).X,map(:).Y,'-k','LineWidth',1.3); 
hold on
m_grid('xtick',(81:8:105),'ytick',(25:5:39.9), 'xticklabels', [], 'yticklabels', [],'box','on','tickdir','in','linest','--','gridcolor',...
     [.6 .6 .6],'linewidth',1.3,'fontsize',10,'fontname','Times New Roman','xaxislocation','bottom','yaxislocation','left');%边框
text(-0.23,0.75,'(d)','fontsize',10,'fontname','Times New Roman','Color','k')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
text(-0.17,0.73,[sprintf('%.4f',GPP_mean),'±',sprintf('%.4f',GPP_std)],'fontsize',10,'fontname','Times New Roman','Color','k')

color=flipud(othercolor('RdBu8'));
colormap(flipud(othercolor('RdBu8')));
caxis([-0.005,0.005]);

subplot_pos = get(ha(4), 'Position'); 

inset_left = subplot_pos(1) + subplot_pos(3)*0.1;
inset_bottom = subplot_pos(2) + subplot_pos(4)*0.13;
inset_width = subplot_pos(3)*0.2;
inset_height = subplot_pos(4)*0.2;


Axes1=axes('Position',[inset_left, inset_bottom, inset_width, inset_height],'Layer','top');
SL=reshape(GPP,[],1);
[row,col]=find(isnan(SL));
SL(row,:)=[];
SL0=SL;
xvalue=(-0.005:0.0005:0.005); 
SL(SL<-0.005|SL>0.005)=[];
pre_posi=length(SL0(SL0>0))/length(SL0(~isnan(SL0)))*100;
pre_neg=length(SL0(SL0<0))/length(SL0(~isnan(SL0)))*100;

[counts,~]=hist(SL,xvalue);
h=bar(xvalue,counts/length(SL)*100,1,'edgecolor','none','LineWidth', 1);

idx = linspace(1,length(color),21);
idx = round(idx);
h.FaceColor = 'flat';
 for i = 1:21
    h.CData(i,:) =color(idx(i),:);
 end
ylim([0 30])
xlim([-0.005 0.005])
set(gca,'xtick',([-0.005:0.005:0.005]),'xticklabels','','tickdir','out','ytick',(0:15:30),'FontName','Times New Roman','Fontsize',8.5)
ylabel('Frequency (%)','FontName','Times New Roman','Fontsize',8.5)



text(-0.0045,24,[num2str(round(pre_neg,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.02,0.44,0.69])
text(0.0001,24,[num2str(round(pre_posi,1)),'%'],'FontName','Times New Roman','Fontsize',8.5,'Color',[0.79,0,0.13])
set(Axes1,'color','none')
GPP_mean=nanmean(GPP,'all')
GPP_std=nanstd(reshape(GPP,[],1))
box off 

caxis([-0.005,0.005]);

subplot_pos1 = get(ha(2), 'Position'); 
cb1 = colorbar('Position', ...
    [subplot_pos1(1)+subplot_pos1(3)+0.01, subplot_pos1(2)+0.017, 0.02, subplot_pos1(4)*0.93]); % [left, bottom, width, height]
set(cb1, 'Ticks', [-0.005:0.005:0.005],'TickLabels',{'-0.005','0','0.005'}, 'FontName', 'Times New Roman', 'FontSize', 10)

ylabel(cb1, 'GPP trend_{diff} (g C m^{-2} d^{-1} y^{-1})', 'FontName', 'Times New Roman', 'FontSize', 10)

subplot_pos2 = get(ha(4), 'Position'); 
cb2 = colorbar('Position', ...
    [subplot_pos2(1)+subplot_pos2(3)+0.01, subplot_pos2(2)+0.017, 0.02, subplot_pos2(4)*0.93]); % [left, bottom, width, height]
set(cb2, 'Ticks', [-0.005:0.005:0.005],'TickLabels',{'-0.005','0','0.005'},  'FontName', 'Times New Roman', 'FontSize', 10)
ylabel(cb2, 'GPP trend_{diff} (g C m^{-2} d^{-1} y^{-1})', 'FontName', 'Times New Roman', 'FontSize', 10)






