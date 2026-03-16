function hf=plot_bar(data,labels)
% plots the mean and ste of different conditions in bars.
% data: matrix (each column a bar) or cell array (each element a bar) of source data

hf=figure;
if isfield(labels,'color')
    color=labels.color;
else
    color={'magenta','cyan','yellow','blue','green','pink'};
end
if isfield(labels,'width')
    wid=labels.width;
else
    wid=0.6;
end
if iscell(data) % if cells of different length array
    nmd=nan(size(data));sed=nan(size(data));
    for idx=1:numel(data)
        nmd(idx)=nanmean(data{idx});
        sed(idx)=ste(data{idx});
    end
    ex=[nanmin(nmd-sed),nanmax(nmd+sed)];
    rangex=[0.9-wid/2,numel(data)+wid/2+0.1];
    rangey=[ex(1)-0.1*diff(ex),ex(2)+0.2*diff(ex)];
    hb=bar(nmd,wid);hold on;
    hb.FaceColor=color{1};
    hp=errorbar(nmd,sed);
    %%% test individual bars
    % for idx=1:numel(data)
    %     p=signrank(data{idx});
    %     ht(idx)=text(idx-0.1,ex(2)+0.1*diff(ex),['p = ',num2str(p,'%.4f')],'FontSize',15);
    % end
    %%% test across bars
    p=ranksum(data{1},data{2});
    ht=text(1.5,ex(2)+0.1*diff(ex),['p = ',num2str(p,'%.4f')],'FontSize',15);
else % if a matrix, plot each bar for each column
    nmd=nanmean(data');sed=ste(data');
    ex=[nanmin(nmd-sed),nanmax(nmd+sed)];
    rangex=[0.9-wid/2,numel(data)+wid/2+0.1];
    rangey=[ex(1)-0.1*diff(ex),ex(2)+0.2*diff(ex)];
    hb=bar(nmd,wid);hold on;
    hp=errorbar(nmd,sed);
    hb.FaceColor=color{1};
    for idx=1:numel(data,1)
        p=signrank(data(idx,:));
        ht(idx)=text(idx-0.1,ex(2)+0.1*diff(ex),['p = ',num2str(p,'%.4f')],'FontSize',15);
    end
end

hp.LineStyle='none';
hp.LineWidth=2;
xticklabels(labels.xtl);
marleneaxes
xlabel(labels.xl)
ylabel(labels.yl)
title(labels.ttl)
axis([rangex,rangey]);

hf.CurrentAxes.FontSize=20;

% if isfield(labels,'monkeyidx')
%     for idx=1:numel(data)
%         h=plot(data{idx}(1,1:labels.monkeyidx),data{idx}(2,1:labels.monkeyidx),'o','Color',color{idx});
%         set(h,'markerfacecolor','none');hold on;
%     end
%     for idx=1:numel(data)
%         h=plot(data{idx}(1,labels.monkeyidx+1:end),data{idx}(2,labels.monkeyidx+1:end),'v','Color',color{idx});
%         set(h,'markerfacecolor','none')
%     end
% else
%     for idx=1:numel(data)
%         if isempty(data{idx})
%             return
%         end
%         h=plot(data{idx}(1,:),data{idx}(2,:),'o','Color',color{idx});
%         set(h,'markerfacecolor','none');hold on;
%     end
% end
% range=[nanmin(cellfun(@(x) nanmin(x(:)),data)),nanmax(cellfun(@(x) nanmax(x(:)),data))];
% plot(range,range,'k--')
% 
% marleneaxes
% % xlabel('Irrelevant')
% % ylabel('Relevant')
% xlabel(labels.xl)
% ylabel(labels.yl)
% title(labels.ttl)
% axis equal;%axis([-0.5 0.5 -0.5 0.5]);
% axis([range,range]);
% 
% 
% 
% for idx=1:numel(data)
%     mcc=data{idx};
%     diffmcc=mcc(1,:)-mcc(2,:);
%     maxmcc=nanmax(mcc(:));minmcc=nanmin(mcc(:));
%     p=signrank(mcc(1,:)-mcc(2,:));
%     if nanmedian(mcc(1,:)-mcc(2,:))<=0
%         flag=0;% mostly southeast
%     else
%         flag=1;
%     end
%     if flag
%         ht=text(range(1)+diff(range)*0.1,range(2)-diff(range)*0.1*idx,['p = ',num2str(p)],'FontSize',20,'Color',color{idx});
%     else
%         ht=text(range(1)+diff(range)*0.6,range(1)+diff(range)*0.1*idx,['p = ',num2str(p)],'FontSize',20,'Color',color{idx});
%     end
%     [val,ind]=nanmin(abs(diffmcc-nanmedian(diffmcc)));
%     % plot(mcc(1,ind),mcc(2,ind),'ko','MarkerSize',10,'markerfacecolor',color{idx},'LineWidth',3,'HandleVisibility','off');
%     plot(nanmean(mcc(1,:)),nanmean(mcc(2,:)),'ko','MarkerSize',10,'markerfacecolor',color{idx},'LineWidth',3,'HandleVisibility','off');
% end
% 
% if numel(data)>1
%     str=[];
%     for idx0=1:numel(data)
%         str=[str,'''',labels.lgd{idx0},'''',','];
%     end
%     if flag
%         eval(['legend(',str,'''location'',''north'')']);
%     else
%         eval(['legend(',str,'''location'',''south'')']);
%     end
% end

end