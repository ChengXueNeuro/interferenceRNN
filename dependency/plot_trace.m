function hf=plot_trace(data,labels)

hf=figure;
if isfield(labels,'color')
    color=labels.color;
else
    color={'red', 'green', 'blue', 'cyan', 'magenta', 'yellow', 'black'}
    %color={'magenta','cyan','yellow','blue','green','pink'};
end

for idx=1:numel(data)
    if isfield(labels,'xvals')
        xvals=labels.xvals;
        if numel(xvals)~=size(data{idx},2)
            disp('error: x values does not match columns')
            return
        end
    else
        xvals=1:size(data(idx,2));
    end
end
if numel(data)>1&&isfield(labels,'lgd')
    str=[];
    for idx0=1:numel(data)
        str=[str,'''',labels.lgd{idx0},'''',','];
    end
    % if flag
    %     eval(['legend(',str,'''location'',''north'')']);
    % else
    %     eval(['legend(',str,'''location'',''south'')']);
    % end
end
lines=[];shades=[];
for idx=1:numel(data)    
    if size(data{idx},1)==2
        lines(idx,:)=data{idx}(1,:);
        shades(idx,:)=data{idx}(2,:);%if already calculated
    elseif size(data{idx},1)>2
        lines(idx,:)=nanmean(data{idx});
        shades(idx,:)=ste(data{idx});%if still multiple traces
    else
        disp('error: too few inputs')
    end
    h=shadedErrorBar(xvals, lines(idx,:), shades(idx,:), 'lineprops', '-');
    h.mainLine.Color=color{idx};
    h.patch.FaceColor=color{idx};
    hold on;
end
if median(lines(:))>mean(ylim)
    flag=0;% mostly north
else
    flag=1;% mostly south
end

marleneaxes;
xlabel(labels.xl);
ylabel(labels.yl);
if isfield(labels,'ttl')
    title(labels.ttl);
end
hf.CurrentAxes.FontSize=20;

if isfield(labels,'xlim')
    xlim(labels.xlim)
end
if isfield(labels,'ylim')
    ylim(labels.ylim)
end

if numel(data)>1
    str=[];
    for idx0=1:numel(data)
        str=[str,'''',labels.lgd{idx0},'''',','];
    end
    if flag
        %eval(['legend(',str,'''location'',''north'')']);
        eval(['legend(',str,'''location'',''north'',''AutoUpdate'',''off'')']);
    else
        %eval(['legend(',str,'''location'',''south'')']);
        eval(['legend(',str,'''location'',''south'',''AutoUpdate'',''off'')']);
    end
end

end