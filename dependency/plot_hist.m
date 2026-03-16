function [n_,hf]=plot_hist(data,labels)

n_=[];
hf=figure;
if isfield(labels,'color')
    color=labels.color;
else
    color={'magenta','cyan','blue','green','pink','yellow'};
end
nmax=nan(1,numel(data));




for idx=1:numel(data)
    if isempty(data{idx})
        return
    end
    if isfield(labels,'cutoff')
        co=labels.cutoff;
    else
        co=0;
    end
    mindat(idx)=prctile(data{idx},co);
    maxdat(idx)=prctile(data{idx},100-co);
end
range=max([abs(mindat),abs(maxdat)]);
resid=mod(log(range/20),log(10));
stepvals=[1,2,5,10];
[~,ind]=min(abs(resid-log(stepvals)));
%step=labels.step*10^round(log(range)/log(10));
if isfield(labels,'array')
    arr=labels.array;
    step=mode(diff(arr));
else
    step=stepvals(ind)*10^floor(log(range/20)/log(10));
    arr=[-ceil(range/step):1:ceil(range/step)]*step;
end
data{idx}(data{idx}==0)=(rand(1,sum(data{idx}==0))-0.5)*eps;
for idx=1:numel(data)
    data{idx}(data{idx}<mindat(idx)|data{idx}>maxdat(idx))=nan;
    n=histcounts(data{idx},arr);
    %n(end-1)=n(end-1)+n(end);n(end)=[];
    temp=[n_;n];
    n_=temp;
    if isfield(labels,'norm')
        if labels.norm
            norm=sum(n);
        else
            norm=1;
        end
    else
        norm=1;
    end
    nmax(idx)=nanmax(n/norm);
    if ~isfield(labels,'style')
        labels.style=0;% 0 (default): histogram; 1: spline
    end
    if labels.style
        hb=plot(arr(1:end-1)+step/2,n/norm,'Color',color{idx},'linewidth',3);hold on;
    else
        hb=bar(arr(1:end-1)+step/2,n/norm);hold on;% plot histogram
        hb.BarWidth=1;hb.FaceColor=color{idx};
        if isfield(labels,'trans')
            hb.FaceAlpha=labels.trans;
            hb.EdgeAlpha=labels.trans;
        end
    end
end
hf.CurrentAxes.XLim=[-range, range];
marleneaxes;
if isfield(labels,'ttl')
    title(labels.ttl)
end
xlabel(labels.xl);ylabel(labels.yl)

gca.YLimMode='manual';
Xlim=[min(arr),max(arr)];Ylim=ylim;
xlim(Xlim);
if isfield(labels,'test0')
    test0=labels.test0;
else
    test0=true;
end
if test0
    plot([0,0],Ylim,'k--','linewidth',3,'HandleVisibility','off');
end

maxn=max(nmax);
for idx=1:numel(data)
    medtag='mean';
    if isfield(labels,'mid')
        medtag=labels.mid;
    end
    if strcmp(medtag,'median')
        med=nanmedian(data{idx}(isfinite(data{idx})));
    elseif strcmp(medtag,'mean')
        med=nanmean(data{idx}(isfinite(data{idx})));
    end
    if isfield(labels,'p')
        p=labels.p;
    else
        p=signrank(data{idx});
    end
    markerH=(Ylim(2)+maxn)/2;
    hm=plot(med,markerH,'v','linewidth',3,'markersize',10,'color',color{idx},'MarkerFaceColor',color{idx},'HandleVisibility','off');
    if test0
        if med<=0
            ht=text(diff(Xlim)*0.1,markerH-diff(Ylim)*0.05*idx,['p = ',num2str(p)],'FontSize',20,'Color',color{idx});
        else
            ht=text(Xlim(1)+diff(Xlim)*0.1,markerH-diff(Ylim)*0.05*idx,['p = ',num2str(p)],'FontSize',20,'Color',color{idx});
        end
    end
    
end

if numel(data)>1&&isfield(labels,'lgd')
    str=[];
    for idx0=1:numel(data)
        str=[str,'''',labels.lgd{idx0},'''',','];
    end
    eval(['legend(',str,'''location'',''northeast'')']);
end
if isfield(labels,'fontsize')
    fs=labels.fontsize;
else
    fs=20;
end
for idx=numel(hf.Children)
    hf.Children(idx).FontSize=fs;
end