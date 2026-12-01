function mdl_lin=compare_measures_release(simdata,varargin)

cleanoutliers=1;
cleanstr='RMSE capped at 1';
argidx = 1;
excludeflag=0;
errlimflag=0;
errlims=[-Inf +Inf];
noiselabelstr='';
while argidx<=length(varargin)
    if strcmpi( varargin{argidx}, 'clean outliers' ) || strcmpi( varargin{argidx}, 'outliers' )
        cleanoutliers = varargin{argidx+1};
        cleanstr=['RMSE capped at ' num2str(cleanoutliers)];
        argidx=argidx+2;
    elseif strcmpi( varargin{argidx}, 'exclude data' ) || strcmpi( varargin{argidx}, 'exclude' )
        excludemodestr=varargin{argidx+1};
        paracutoff=varargin{argidx+2};
        if strcmpi(excludemodestr,'para') || strcmpi( excludemodestr, 'X' )
            excludeflag=1;
        elseif strcmpi(excludemodestr,'error') || strcmpi( excludemodestr, 'RMSE' )
            excludeflag=2;
        elseif strcmpi(excludemodestr,'Floquet')
            excludeflag=3;
        else
            error('Wrong excludemode string.');
        end
        argidx=argidx+3;
    elseif strcmpi( varargin{argidx}, 'error limits' ) || strcmpi( varargin{argidx}, 'y limits' ) || strcmpi( varargin{argidx}, 'ylims')
        errlimflag=1;
        errlims=varargin{argidx+1};
        argidx=argidx+2;
    else
        argidx=argidx+1;
    end
end

parameters=simdata.parameters;

[CTX,X]=fig_RNN_scan_release(simdata,'clean outliers',cleanoutliers);

% Xraw=X;
if(excludeflag==1)
    exclidx=X<paracutoff;
elseif(excludeflag==2)
    tmp=CTX.RMSE_test;
    exclidx=tmp<paracutoff;
elseif(excludeflag==3)
    tmp=CTX.FLOQUET_avrg;
    exclidx=tmp<=paracutoff;
else
    exclidx=true(size(X));
end

%% read data
logerr=log(CTX.RMSE_test(exclidx));

dim_FT=CTX.DIM_FT_avrg(exclidx);

logcond_total=log(CTX.COND_TOTAL_avrg(exclidx));

if(excludeflag>0)
    logerr_raw=log(CTX.RMSE_test);
    dim_FT_raw=CTX.DIM_FT_avrg;
    logcond_total_raw=log(CTX.COND_TOTAL_avrg);
    RAW(:,1)=logerr_raw;
    RAW(:,2)=dim_FT_raw;
    RAW(:,3)=logcond_total_raw;
end

%% fit linear models
linstr{2,1}='dim';
linstr{3,1}='log(CN)';

mdl_lin{2,1}=fitlm(dim_FT,logerr);
mdl_lin{3,1}=fitlm(logcond_total,logerr);

%% plot linear fits
FS=10;
LW=1.0;
MS=22;
sx=7;
sy=7;
set(0,'defaultAxesFontName', 'Arial');
cmp = get(groot,'DefaultAxesColorOrder');
[nr, nc]=size(linstr');

figlin=figure;
set(figlin,'papertype','A4','Units', 'centimeters', 'position', [5,40,(nc+1)*sx,nr*sy]);
tiledlayout(nr,nc,'TileSpacing','compact','Padding','compact');

%%%%%%%%%%%%%%%%%%%%%%%%%
% parameters
nexttile(1);
print_parameters(parameters,cleanstr,noiselabelstr);

%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:nc
    for j=1:nr
        if(i==1 && j==1)
        else
            ax(i)=nexttile((i-1)*nr+j); %#ok<AGROW>
            hold on;
            if(excludeflag>0)
                plot(RAW(:,i),logerr_raw,'o','MarkerSize',6,'MarkerFaceColor',cmp(4,:),'MarkerEdgeColor',cmp(4,:));
            end
            pp=plot(mdl_lin{i,j});
            if(j>1)
                ystr='';
            else
                ystr='log RMSE';
            end
            Set_compare_measures_FigureProperties(pp,gca,linstr{i,j},ystr,FS,MS,LW,cmp(1,:),0)
            mdl_lin_text(mdl_lin{i,j},pp);
            if(errlimflag==1)
                ylim(errlims);
            end
            
        end
    end
end
linkaxes(ax,'y');

end

function mdl_lin_text(mdl,hp)
tmptable=mdl.anova;
Npval=size(tmptable,1)-1;
Rsquaredstr=num2str(round(mdl.Rsquared.Ordinary,2));
pval=[];
for i=1:Npval
    pval=[pval; round(tmptable.pValue(i),2,'significant')]; %#ok<AGROW>
end

annostr={ ['R^2 = ' Rsquaredstr];};
for i=1:Npval
    annostr=[annostr; 'p_' num2str(i) ' = ' num2str(pval(i))]; %#ok<AGROW>
end
xpos=min(hp(1).XData)+std(hp(1).XData)*0.1;
ypos=max(hp(1).YData)+std(hp(1).YData)*0.2;
text(xpos,ypos,annostr,'Fontsize',9);
end

function Set_compare_measures_FigureProperties(ph,ah,Xstr,Ystr,FS,MS,LW,Color,xlogflag)
% ph = plot handle
% ah = axis handle

if(~isempty(ph))
    ph(1).Color=Color;
    ph(1).Marker='.';
    ph(1).MarkerSize=MS;
    ph(2).Color='k';
    ph(2).LineWidth=LW;
    if(length(ph)>2)
        ph(3).Color='k';
        ph(3).LineWidth=LW;
    end
    if(length(ph)>3)
        ph(4).LineWidth=LW;
        ph(4).Color='k';
    end
end
title('');

if(xlogflag==1)
    set(ah, 'XScale', 'log');
    xtickformat(ah,'%g');
end
axis(ah, 'square');
xlabel(Xstr,'FontSize',FS);
ylabel(Ystr,'FontSize',FS);
set(ah, 'TickDir', 'out');
box off;
set(ah,'FontSize',FS);
set(ah, 'Color', 'None');
legend off;

end

function print_parameters(parameters,cleanstr,noiselabelstr)
LRstring=parameters.learningrule;
SIGstring=parameters.signaltype;
RNNactstring=parameters.activation_function;
if(parameters.flags.LRflag>=2)
    SIGMALSstring=[' with \sigma_{LS} = ', num2str(parameters.sigmaLS(end))];
else
    SIGMALSstring='';
end

parastring1=['N_{ctx} = ', num2str(parameters.Ncx(end)), ', \sigma_N = ', num2str(parameters.sigmaN(end))];
parastring2=['g = ', num2str(parameters.g(end)), ', w = ', num2str(parameters.lambda(end)), ', \sigma_{Amp} = ', num2str(parameters.sigAmp(end))];

xpos=0;
ypos=1.1;
ystep=0.11;
text(xpos,ypos-1*ystep,['Noise: ', noiselabelstr], 'FontWeight', 'Bold');
text(xpos,ypos-2*ystep,cleanstr, 'FontWeight', 'Bold');
text(xpos,ypos-3*ystep,['LR: ', LRstring, SIGMALSstring], 'FontWeight', 'Bold');
text(xpos,ypos-4*ystep,SIGstring, 'FontWeight', 'Bold');
text(xpos,ypos-5*ystep,['RNN act: ', RNNactstring], 'FontWeight', 'Bold');
text(xpos,ypos-6*ystep,parastring1, 'FontWeight', 'Bold');
text(xpos,ypos-7*ystep,parastring2, 'FontWeight', 'Bold');

text(xpos,ypos-9*ystep,['N_{real} = ', num2str(parameters.Nreal)], 'FontWeight', 'Bold');
axis off ;
end