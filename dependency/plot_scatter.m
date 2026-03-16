function hf=plot_scatter(data,labels)

hf=figure;
if isfield(labels,'color')
    color=labels.color;
else
    color={'magenta','cyan','yellow','blue','green','pink'};
end
if isfield(labels,'analysis')
    analy=labels.analysis;%'lr' for linear regression
else
    analy='cf';%compare
end


if isfield(labels,'monkeyidx')
    for idx=1:numel(data)
        h=plot(data{idx}(1,1:labels.monkeyidx(idx)),...
            data{idx}(2,1:labels.monkeyidx(idx)),'o','Color',color{idx});
        set(h,'markerfacecolor','none');hold on;
    end
    for idx=1:numel(data)
        h=plot(data{idx}(1,labels.monkeyidx(idx)+1:end),...
            data{idx}(2,labels.monkeyidx(idx)+1:end),'v','Color',color{idx});
        set(h,'markerfacecolor','none')
    end
else
    for idx=1:numel(data)
        if isempty(data{idx})
            return
        end
        h=plot(data{idx}(1,:),data{idx}(2,:),'o','Color',color{idx});
        set(h,'markerfacecolor','none');hold on;
    end
end
range=[nanmin(cellfun(@(x) nanmin(x(:)),data)),nanmax(cellfun(@(x) nanmax(x(:)),data))];
if diff(range)==0
    disp('warning: all data has the same value')
    keyboard
end
marleneaxes
if strcmp(analy,'cf')
    plot(range,range,'k--')
    axis equal;%axis([-0.5 0.5 -0.5 0.5]);
    axis([range,range]);
elseif isfield(labels,'range')
    range=labels.range;
    axis equal
    axis([range,range]);
end


% xlabel('Irrelevant')
% ylabel('Relevant')
xlabel(labels.xl)
ylabel(labels.yl)
title(labels.ttl)


hf.CurrentAxes.FontSize=20;

for idx=1:numel(data)
    mcc=data{idx};
    diffmcc=mcc(1,:)-mcc(2,:);
    maxmcc=nanmax(mcc(:));minmcc=nanmin(mcc(:));
    
    if nanmedian(mcc(1,:)-mcc(2,:))<=0
        flag=0;% mostly southeast
    else
        flag=1;
    end
    if strcmp(analy,'cf')
        p=signrank(mcc(1,:)-mcc(2,:));
        plot(range,range,'k--')
        [val,ind]=nanmin(abs(diffmcc-nanmedian(diffmcc)));
        % plot(mcc(1,ind),mcc(2,ind),'ko','MarkerSize',10,'markerfacecolor',color{idx},'LineWidth',3,'HandleVisibility','off');
        plot(nanmean(mcc(1,:)),nanmean(mcc(2,:)),'ko','MarkerSize',10,'markerfacecolor',color{idx},'LineWidth',3,'HandleVisibility','off');
    elseif strcmp(analy,'lr')
        [r,tp] = corr(mcc','Type','Kendall','rows','complete');
        p=tp(1,2);nind=isnan(sum(mcc));
        coeff=polyfit(mcc(1,~nind),mcc(2,~nind),1);
        plot(range,range*coeff(1)+coeff(2),'Color',color{idx},'HandleVisibility','off');
    end
    if flag
        ht=text(range(1)+diff(range)*0.1,range(2)-diff(range)*0.05*idx,['p = ',num2str(p)],'FontSize',20,'Color',color{idx});
    else
        ht=text(range(1)+diff(range)*0.6,range(1)+diff(range)*0.05*idx,['p = ',num2str(p)],'FontSize',20,'Color',color{idx});
    end
    
end

if numel(data)>1
    str=[];
    for idx0=1:numel(data)
        str=[str,'''',labels.lgd{idx0},'''',','];
    end
    if flag
        eval(['legend(',str,'''location'',''north'')']);
    else
        eval(['legend(',str,'''location'',''south'')']);
    end
end

end