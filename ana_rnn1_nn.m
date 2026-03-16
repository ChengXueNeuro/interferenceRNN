% use "ctrl" + "," to collapse all code and look for the analyses
%% Pipeline: paths
UseCurrentDirectory0='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/2018_ruleSwitching/reducedData/other/';
UseCurrentDirectory1='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/2018_ruleSwitching/reducedData/';
UseCurrentDirectory2='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/2023_WMrnn/data/';
UseCurrentDirectory3='/Users/chengxue/PycharmProjects/psychRNNTutorial/';
UseCurrentDirectory4='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/2018_ruleSwitching/variants/ustim/';%ustim sessions
Dpath='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/23_humanPsychophysics/for Christi/1st set/Gorilla/';
Dpath0='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/23_humanPsychophysics/for Christi/2nd set/Gorilla/';
Dpath1='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/23_humanPsychophysics/Gorilla/3rd data/';
Dpath2='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/23_humanPsychophysics/Gorilla/4th data/';
Dpath3='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Projects/23_humanPsychophysics/Gorilla/figureData/';
Fpath='/Users/chengxue/Dropbox/ChengXue_SyncFolder/Manucripts/2024 XueC/Nature Neuroscience/revision 3/figures/';
%cd(UseCurrentDirectory1);
redfiles=dir([UseCurrentDirectory1 'reduced_eye*.mat']);
redfiles_v1us=dir([UseCurrentDirectory4 'reduced_*.mat']);%all V1
redfiles_7aus=dir([UseCurrentDirectory4 '7a/reduced_*.mat']);%all 7a
latencyV1=0.034; % 34 ms for V1 (1998 Schmolesky et al., shortest)
latency7a=0.080; % 80ms for 7a


%% monkey: [Figure S1D] Are V1 trial by trial reflecting confidence? (train with [sl1], fix [sl1,sl2,chosentask]): is certainty related to perception sensitivity?
% SRrel=nan(2,length(redfiles));BCrel=nan(2,length(redfiles));
% SRirr=nan(2,length(redfiles));BCirr=nan(2,length(redfiles));
SRsl=[];SRsf=[];%errsl=nan(1,300);errsf=nan(1,300);
for idx6=1:length(redfiles)
        sesname=redfiles(idx6).name
    load([redfiles(idx6).folder filesep redfiles(idx6).name],'all*','tag*','ts*');
    if numel(tag_choice)<480
        valid(idx6)=0;
        continue;
    end
    getIndices;
    a7a1=nan(size(allSpk7a));
    V10=nan(size(allSpkV1));
    V11=nan(size(allSpkV1));
    V12=nan(size(allSpkV1));
    a7aproj=nan(size(allSpk7a,2),1);
    for idx7=1:size(allSpk7a,2)
        a7a1(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)+latency7a&x<ts_events(6,idx7)+latency7a),allSpk7a(:,idx7));%during gap
        V10(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)-0.2&x<ts_events(4,idx7)),allSpkV1(:,idx7));%before 1st stim
        V11(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)+latencyV1&x<ts_events(5,idx7)+latencyV1),allSpkV1(:,idx7));%during 1st stim
        V12(:,idx7)=cellfun(@(x) sum(x>ts_events(6,idx7)+latencyV1&x<ts_events(7,idx7)+latencyV1),allSpkV1(:,idx7));%during 2nd stim
    end
    %%% delete nonresponsive V1
    ind_del=mean(V11,2)<1.25*mean(V10,2)|mean(V11,2)<1;%PNAS 2020 criteria
    tempV11=V11;V11(ind_del,:)=[];
    tempV12=V12;V12(ind_del,:)=[];
    nV1=size(V11,1);
    if nV1<3
        continue
    end
    %%% normalize V1
    zV1=zscore([V11 V12]');
    zV11=zV1(1:size(allSpkV1,2),:);
    zV12=zV1(size(allSpkV1,2)+1:end,:);
    V1diff=zV12;
    %%% find 7a belief strength
    x=zscore(a7a1');
    tag=chosentask;
    ind_del=isnan(sum(x,2));
    x(ind_del,:)=[];tag(ind_del)=[];
    [c,err,post,logl,str]=classify(x,x,tag);
    a7aperf=1-err;
    a7aproj= (str(1,2).const + x*str(1,2).linear)';
    

    temprel=[];tempirr=[];isn=circshift(iSwitch,-1);
    %%% if using V1 to decode SL
    [Conditions0,~,Condition_IDX0] = unique([sl1]','rows');
    numcond0=length(unique(Condition_IDX0));
    err=nan(1,numcond0);strings=cell(1,numcond0);
    V1proj_sl=nan(size(tag_choice));
    for idxq=1:numcond0 % for every starting stimulus, find SL hyperplane and projections
        tempind=Condition_IDX0==idxq;
        x=V1diff(tempind&sldiff',:);tag=sldiff(tempind&sldiff')<0;
        ind_del=isnan(sum(x,2));
        x(ind_del,:)=[];tag(ind_del)=[];
        try
            [c,err(idxq),post,logl,strings{idxq}]=classify(x,x,tag);
            errsl=err(idxq)
            if errsl>0.25,
                continue
            end
            V1proj_sl(tempind)= strings{idxq}(1,2).const + V1diff(tempind,:)*strings{idxq}(1,2).linear;
        catch
            %keyboard
        end
    end % find SL hyperplane
    [Conditions,~,Condition_IDX] = unique([sl1;sl2]','rows');
    numcond=length(unique(Condition_IDX));
    temp=[];
    for idxq=1:numcond
        % for all non-rewards with certain 1st 2nd stim with certain choice.
        tempind=Condition_IDX'==idxq&tag_choice==3&~rewarded&isfinite(V1proj_sl);
        ind0=find(tempind);
        if sum(tempind)>20
            inds=ind0(V1proj_sl(tempind)<nanmedian(V1proj_sl(tempind)));
            indw=ind0(V1proj_sl(tempind)>nanmedian(V1proj_sl(tempind)));
            temp=[sum(isn(inds))/numel(inds);...
                sum(isn(indw))/numel(indw);];
            SRsl=[SRsl,[temp;Conditions(idxq,:)';3;idx6]];
        else
            sum(tempind);
        end        
            
        tempind=Condition_IDX'==idxq&tag_choice==4&~rewarded&isfinite(V1proj_sl);
        ind0=find(tempind);
        if sum(tempind)>20
            inds=ind0(V1proj_sl(tempind)>nanmedian(V1proj_sl(tempind)));
            indw=ind0(V1proj_sl(tempind)<nanmedian(V1proj_sl(tempind)));
            temp=[sum(isn(inds))/numel(inds);...
                sum(isn(indw))/numel(indw);];
            SRsl=[SRsl,[temp;Conditions(idxq,:)';4;idx6]];
        else
            sum(tempind);
        end
    end
    
    %%% if using V1 to decode SF
    [Conditions0,~,Condition_IDX0] = unique([sf1]','rows');
    numcond0=length(unique(Condition_IDX0));
    err=nan(1,numcond0);strings=cell(1,numcond0);
    V1proj_sf=nan(size(tag_choice));
    for idxq=1:numcond0
        tempind=Condition_IDX0==idxq;
        x=V1diff(tempind&sfdiff',:);tag=sfdiff(tempind&sfdiff')<0;
        ind_del=isnan(sum(x,2));
        x(ind_del,:)=[];tag(ind_del)=[];
        try
            [c,err(idxq),post,logl,strings{idxq}]=classify(x,x,tag);
            errsf=err(idxq)
            if errsf>0.25
                continue
            end
            V1proj_sf(tempind)= strings{idxq}(1,2).const + V1diff(tempind,:)*strings{idxq}(1,2).linear;
        catch
            %keyboard
        end
    end% find SF hyperplane
    [Conditions,~,Condition_IDX] = unique([sf1;sf2]','rows');
    numcond=length(unique(Condition_IDX));
    temp=[];
    for idxq=1:numcond
        tempind=Condition_IDX'==idxq&tag_choice==1&~rewarded&isfinite(V1proj_sf);
        ind0=find(tempind);
        if sum(tempind)>20
            inds=ind0(V1proj_sf(tempind)<nanmedian(V1proj_sf(tempind)));
            indw=ind0(V1proj_sf(tempind)>nanmedian(V1proj_sf(tempind)));
            temp=[sum(isn(inds))/numel(inds);...
                sum(isn(indw))/numel(indw);];
            SRsf=[SRsf,[temp;Conditions(idxq,:)';1;idx6]];
        else
            sum(tempind);
        end        
            
        tempind=Condition_IDX'==idxq&tag_choice==2&~rewarded&isfinite(V1proj_sf);
        ind0=find(tempind);
        if sum(tempind)>20
            inds=ind0(V1proj_sf(tempind)>nanmedian(V1proj_sf(tempind)));
            indw=ind0(V1proj_sf(tempind)<nanmedian(V1proj_sf(tempind)));
            temp=[sum(isn(inds))/numel(inds);...
                sum(isn(indw))/numel(indw);];
            SRsf=[SRsf,[temp;Conditions(idxq,:)';2;idx6]];
        else
            sum(tempind);
        end
    end
end

plotlabels.xl='Low confidence switch rate - high confidence switch rate';% row 1,3
plotlabels.yl='Proportion of conditions';% row 2,4
plotlabels.monkeyidx=75;
plotlabels.ttl='Monkeys switch to a different task more after unrewarded trials with higher V1 confidence';
plotlabels.style=0;
plotlabels.color={[0.5 0.5 0.5]};
plotlabels.array=-0.425:0.05:0.425;
[~,hf]=plot_hist({[SRsl(2,:)-SRsl(1,:),SRsf(2,:)-SRsf(1,:)]},plotlabels);
Fname='m_v1conf_hist';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])
keyboard



plotlabels.xl='Stronger';
plotlabels.yl='Weaker';
plotlabels.ttl='Switch rate';
plotlabels.lgd={'SL','SF'};
plot_scatter({SRsl(1:2,:),SRsf(1:2,:)},plotlabels);



plotlabels.cutoff=0;
plotlabels.xl='Strong confidence - weak confidence';
plotlabels.yl='Number of conditions';
plotlabels.ttl='Difference in switch rate';
plotlabels.array=-0.5:0.05:0.5;
plotlabels.norm=1;
plot_hist({[SRsl(1,:)-SRsl(2,:),SRsf(1,:)-SRsf(2,:)]},plotlabels);


plotlabels.ttl='Belief(7a) ~ sensitivity(V1) of relevant SF';
plot_hist({CCsf_signed(1,CCsf_signed(4,:)==2)},plotlabels);
plotlabels.ttl='Belief(7a) ~ sensitivity(V1) of irrelevant SL';
plot_hist({CCsl_signed(1,CCsl_signed(4,:)==2)},plotlabels);
plotlabels.ttl='Belief(7a) ~ sensitivity(V1) of irrelevant SF';
plot_hist({CCsf_signed(1,CCsf_signed(4,:)==1)},plotlabels);

plotlabels.ttl='Belief(7a) ~ sensitivity(V1) of SL';
plot_hist({CCsl_signed(1,:)},plotlabels);
plotlabels.ttl='Belief(7a) ~ sensitivity(V1) of SF';
plot_hist({CCsf_signed(1,:)},plotlabels);






plotlabels.xl='unsigned correlation coefficient';
plot_hist({CC_unsigned(2,:)},plotlabels);
plotlabels.ttl='Belief(7a) ~ sensitivity(V1) SL';
plot_hist({CC_unsigned(1,:)},plotlabels);

figure;histogram(CCsl_signed,-0.2:0.01:0.2);
hold on;Ylim=ylim;
plot([0,0],Ylim,'k');
plot(nanmedian(CCsl_signed),Ylim(2)*0.9,'v');
ht=text(-0.2,10,['p = ',num2str(signrank(CCsl_signed))],'FontSize',20,'Color','magenta');
xlabel('Correlation coefficient');ylabel('Condition count');
title('V1 spatial location ~ 7a belief strength')
%legend('Exploration','Exploitation','location','northwest')

figure;histogram(-CCsf_signed,-0.2:0.01:0.2);
hold on;Ylim=ylim;
plot([0,0],Ylim,'k');
plot(nanmedian(-CCsl_signed),Ylim(2)*0.9,'v');
ht=text(-0.2,10,['p = ',num2str(signrank(CCsf_signed))],'FontSize',20,'Color','magenta');
xlabel('Correlation coefficient');ylabel('Condition count');
title('V1 spatial frequency ~ 7a belief strength')

figure;histogram(CC_signed(1,:))
nanmedian(CC_signed(1,:))
nanmedian(CC_signed(2,:))
signrank(CC_signed(1,:))
signrank(CC_signed(2,:))
signrank(CC_unsigned(1,:))
signrank(CC_unsigned(2,:))
figure;histogram(-CC_signed(2,:))
disp('dww');
%% human: [figure 1G] confidence cost / correlation: +correlation between task confidence and relevant confidence.
load([Dpath3 '1G_percconf.mat'],'ss');
pfso=nan(2,numel(ss));pfsf=nan(2,numel(ss));%1:after rewarded 2:after unrewarded
Nperm=100;
cons=[];% how well does the second choice match the first
conf=[];% 1: relevant; 2: irrelevant;
bperf=[];%1: relevant; 2: irrelevant;
confRew=[];% 1: after reward; 2: after non-reward;
ccr=[];ccir=[];
for idx=1:numel(ss)
    t=[];
    for idx1=1:numel(ss(idx).data)
        if size(ss(idx).data{idx1},1)>0
            t=[t;ss(idx).data{idx1}];
        end
    end
    if size(t,1)<50
        continue
    end
    getIndices_psy
    choice=t.CHOICE;
    cr=t.CHOICER;
    tc=t.TCONF;
    sfc=t.SFCONF;
    soc=t.SOCONF;
    temp=[mean(abs(sfc(tc<0))),mean(abs(soc(tc>0)));mean(abs(sfc(tc>0))),mean(abs(soc(tc<0)))];
    conf=[conf,temp];
    temp1=corrcoef([tc(tc>0),abs(soc(tc>0))]);
    temp2=corrcoef([-tc(tc<0),abs(sfc(tc<0))]);
    ccr=[ccr,[temp1(1,2);temp2(1,2)]];
    temp2=corrcoef([tc(tc>0),abs(sfc(tc>0))]);
    temp1=corrcoef([-tc(tc<0),abs(soc(tc<0))]);
    ccir=[ccir,[temp1(1,2);temp2(1,2)]];
    cons=[cons,sum(cr==choice)/sum(isfinite(cr)&isfinite(choice))];
end

% plot histogram of correlation coefficients
plotlabels.cutoff=0;
plotlabels.xl='Correlation coefficient';
plotlabels.yl='Proportion of participants';
plotlabels.ttl='Belief - SL perception correlations';
plotlabels.color={'magenta','cyan'};
plotlabels.array=-1:0.1:1;
plotlabels.style=1;
plotlabels.norm=1;
plotlabels.lgd={'Location task','Orientation task'};
plotlabels.fontsize=20;
[nh,hf]=plot_hist({ccr(1,:),ccr(2,:)},plotlabels);
savefig(gcf,[Fpath,'h_confidence_cost.fig'])
exportgraphics(gcf,[Fpath,'h_confidence_cost.eps'],'BackgroundColor','none','ContentType','vector')
keyboard


%% human: [figure 1E] task confidence and perceptual confidence after 1nr and 2nrs.: +correlation between task confidence and relevant confidence.
load([Dpath3 '1E_taskconf.mat'],'ss');
%ss=[ss0,ss1,ss2];
%1:after rewarded 2:after 1 unrewarded 3:after 3 unrewarded
pfo=nan(3,numel(ss));pff=nan(3,numel(ss));
cftask=nan(3,numel(ss));cfperc=[];%cfperc=nan(3,numel(ss));
Nperm=100;
cons=[];% how well does the second choice match the first
conf=[];% 1: relevant; 2: irrelevant;
bperf=[];%1: relevant; 2: irrelevant;
confRew=[];% 1: after reward; 2: after non-reward;
ccr=[];ccir=[];
for idx=1:numel(ss)
    t=[];
    for idx1=1:numel(ss(idx).data)
        if size(ss(idx).data{idx1},1)>0
            t=[t;ss(idx).data{idx1}];
        end
    end
    if size(t,1)<50
        continue
    end
    getIndices_psy
    choice=t.CHOICE';
    cr=t.CHOICER;
    tc=t.TCONF;
    sfc=t.SFCONF;soc=t.SOCONF;
    % sfc(isnan(sfc))=0;
    % soc(isnan(soc))=0;
    ofc=sfc+soc;
    % choice: % 1~4:f-;f+;o-;o+;
    % chosentask: 1 f 2 o
    pr=prevReward;
    ppr=circshift(prevReward,1);
    pff(:,idx)=[sum(choice==corsf&pr)/sum(chosentask==1&pr);...
        sum(choice==corsf&~pr)/sum(chosentask==1&~pr);...
        sum(choice==corsf&~pr&~ppr)/sum(chosentask==1&~pr&~ppr)];

    pfo(:,idx)=[sum(choice==corso&pr)/sum(chosentask==2&pr);...
        sum(choice==corso&~pr)/sum(chosentask==2&~pr);...
        sum(choice==corso&~pr&~ppr)/sum(chosentask==2&~pr&~ppr)];

    cftask(:,idx)=[nanmean(abs(tc(pr)));nanmean(abs(tc(~pr)));nanmean(abs(tc(~pr&~ppr)))];
    %%% perceptual confidence 
    temp=[[nanmean(abs(sfc(pr)));nanmean(abs(sfc(~pr)));nanmean(abs(sfc(~pr&~ppr)))],...
        [nanmean(abs(soc(pr)));nanmean(abs(soc(~pr)));nanmean(abs(soc(~pr&~ppr)))]];%separate orientation and frequency tasks
    cfperc=[cfperc,temp];

    
    sfc=t.SFCONF;
    soc=t.SOCONF;
    temp=[mean(abs(sfc(tc<0))),mean(abs(soc(tc>0)));mean(abs(sfc(tc>0))),mean(abs(soc(tc<0)))];
    conf=[conf,temp];
    temp1=corrcoef([tc(tc>0),abs(soc(tc>0))]);
    temp2=corrcoef([-tc(tc<0),abs(sfc(tc<0))]);
    ccr=[ccr,[temp1(1,2);temp2(1,2)]];
    temp2=corrcoef([tc(tc>0),abs(sfc(tc>0))]);
    temp1=corrcoef([-tc(tc<0),abs(soc(tc<0))]);
    ccir=[ccir,[temp1(1,2);temp2(1,2)]];
    cons=[cons,sum(cr==choice)/sum(isfinite(cr)&isfinite(choice))];
end

data2={pff(2,:)-pff(1,:),pff(3,:)-pff(1,:),...
    pfo(2,:)-pfo(1,:),pfo(3,:)-pfo(1,:)};
plotlabels.xl='';
plotlabels.yl='Performance change';
plotlabels.ttl='Perceptual performance drop with task uncertainty';
plotlabels.xtl={'Freq. after 1\newline non-rewards','Freq. after 2\newline non-rewards',...
    'Orient. after 1\newline non-rewards','Orient. after 2\newline non-rewards'};
hf=plot_bar(data2,plotlabels);
Fname='h_perf_cost_bar';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

data2={cftask(2,:)-cftask(1,:),cftask(3,:)-cftask(1,:)};
plotlabels.xl='';
plotlabels.yl='Task confidence change';
plotlabels.ttl='Task confidence drop with task uncertainty';
plotlabels.xtl={'After 1\newline non-rewards','After 2\newline non-rewards'};
hf=plot_bar(data2,plotlabels);
Fname='h_taskConf_cost_bar';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

data2={cfperc(2,:)-cfperc(1,:),cfperc(3,:)-cfperc(1,:)};
plotlabels.xl='';
plotlabels.yl='Perceptual confidence change';
plotlabels.ttl='Perceptual confidence drop with task uncertainty';
plotlabels.xtl={'After 1\newline non-rewards','After 2\newline non-rewards'};
hf=plot_bar(data2,plotlabels);
Fname='h_percConf_cost_bar';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

% plot histogram of correlation coefficients
plotlabels.cutoff=0;
plotlabels.xl='Correlation coefficient';
plotlabels.yl='Proportion of participants';
plotlabels.ttl='Belief - SL perception correlations';
plotlabels.color={'magenta','cyan'};
plotlabels.array=-1:0.1:1;
plotlabels.style=1;
plotlabels.norm=1;
plotlabels.lgd={'Location task','Orientation task'};
plotlabels.fontsize=20;
[nh,hf]=plot_hist({ccr(1,:),ccr(2,:)},plotlabels);
savefig(gcf,[Fpath,'h_confidence_cost.fig'])
exportgraphics(gcf,[Fpath,'h_confidence_cost.eps'],'BackgroundColor','none','ContentType','vector')
keyboard

plotlabels.xl='reward';% row 1,3
plotlabels.yl='non-reward';% row 2,4
plotlabels.ttl='Perceptual performance';
plotlabels.lgd={'freq task','orient task'};
plot_scatter({pfso,pfsf},plotlabels);
exportgraphics(gcf,[Fpath,'h_scatter_perf_cost.eps'],'BackgroundColor','none','ContentType','vector')

keyboard






%% monkey: [figure 1E] task confidence and perceptual confidence after 1nr and 2nrs.: +correlation between task confidence and relevant confidence.
taskdec=nan(2,length(redfiles));
choicedec=nan(4,length(redfiles));
switchdec=nan(1,length(redfiles));
prewdec=nan(1,length(redfiles));
crewdec=nan(1,length(redfiles));
cftask=nan(3,numel(redfiles));% task confidence
dcftask=nan(2,numel(redfiles));% 7a confidence reduction after 1 and 2 nr
for idx6=1:length(redfiles)
    redfiles(idx6).name
    load([redfiles(idx6).folder filesep redfiles(idx6).name]);
    if numel(tag_choice)<480
        continue;
    end

    getIndices;
    V11=nsp_V1(:,tag_stim==1);%V1 response to stim 1 and 2
    V12=nsp_V1(:,tag_stim==2);
    a7a1=nsp_7a(:,tag_stim==1);%V1 response to stim 1 and 2
    a7a2=nsp_7a(:,tag_stim==2);
    a7agap=nan(size(a7a1));
    V1pre=nan(size(V11));
    %a7apre=nan(size([a7a1;V11]));
    a7aproj=nan(size(allSpk7a,2),1);
    for idx7=1:size(a7a1,2)
        V1pre(:,idx7)=cellfun(@(x) sum(x>ts_events(5,idx7)&x<ts_events(5,idx7)+0.3),allSpkV1(:,idx7));%during gap
        a7agap(:,idx7)=cellfun(@(x) sum(x>ts_events(5,idx7)&x<ts_events(5,idx7)+0.3),allSpk7a(:,idx7));%during gap
    end
    choice=tag_choice;
    Nperm=100;
    temp=zscore(a7agap');
    %%% find 7a belief strength
    tag=chosentask;
    ind_del=isnan(sum(temp,2));
    temp(ind_del,:)=[];tag(ind_del)=[];
    [c,err,post,logl,str]=classify(temp,temp,tag);
    a7aperf=1-err;
    a7aproj= (str(1,2).const + temp*str(1,2).linear)';
    tc=a7aproj;
    pr=prevReward;
    ppr=circshift(prevReward,1);
    cftask(:,idx)=[nanmean(abs(tc(pr)));nanmean(abs(tc(~pr)));nanmean(abs(tc(~pr&~ppr)))];


    try
    %%% downsample
        indnorew=find(~prevReward);
        try
           indrew=randsample(find(prevReward),sum(~prevReward));
        catch
            disp('rewarded<unrewarded')
            indrew=randsample(find(prevReward),sum(~prevReward),1);
        end
        taskdec(1,idx6)=classify_balanced(temp(indrew,:),chosentask(indrew),Nperm);
        taskdec(2,idx6)=classify_balanced(temp(indnorew,:),chosentask(indnorew),Nperm);
        choicedec(1,idx6)=classify_balanced(temp(chosentask==1,:),tag_choice(chosentask==1),Nperm);
        choicedec(3,idx6)=classify_balanced(temp(chosentask==2,:),tag_choice(chosentask==2),Nperm);

        prewdec(idx6)=classify_balanced(zscore(a7apre'),prevReward,Nperm);
        crewdec(idx6)=classify_balanced(zscore(a7apre'),rewarded,Nperm);
    catch ME
        disp(ME.message)
    end
end

data2={cftask(2,:)-cftask(1,:),cftask(3,:)-cftask(1,:)};
plotlabels.xl='';
plotlabels.yl='Task confidence change';
plotlabels.ttl='Monkey task confidence drop with task uncertainty';
plotlabels.xtl={'After 1\newlinenon-rewards','After 2\newlinenon-rewards'};
hf=plot_bar(data2,plotlabels);
Fname='m_taskConf_cost_bar';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

keyboard;




%% monkey: [figure 4B] rew vs norew: decodability to 1st stim, 1) rew higher decodable rel info. 2) norew higher decodable irrel info. saved in 'stim.mat'
llr=[];% sl decoding on sl dimension when sl relevant 1: after reward 2: after non-reward
llir=[];lfr=[];lfir=[];
flr=[];flir=[];ffr=[];ffir=[];
for idx6=1:length(redfiles)
    if contains(redfiles(max([1,idx6-1])).name,'FO')&~contains(redfiles(idx6).name,'GH')
        monkeyidx=[size(llr,2),size(ffr,2)];
    end
    redfiles(idx6).name
    load([redfiles(idx6).folder filesep redfiles(idx6).name]);
    if numel(tag_choice)<320
        continue;
    end
    getIndices
    a7a1=nan(size(allSpk7a));
    V10=nan(size(allSpkV1));
    V11=nan(size(allSpkV1));
    V12=nan(size(allSpkV1));
    a7aproj=nan(size(allSpk7a,2),1);
    for idx7=1:size(allSpk7a,2)
        a7a1(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)+latency7a&x<ts_events(6,idx7)+latency7a),allSpk7a(:,idx7));%during gap
        V10(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)-0.2&x<ts_events(4,idx7)),allSpkV1(:,idx7));%before 1st stim
        V11(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)+latencyV1&x<ts_events(5,idx7)+latencyV1),allSpkV1(:,idx7));%during 1st stim
        V12(:,idx7)=cellfun(@(x) sum(x>ts_events(6,idx7)+latencyV1&x<ts_events(7,idx7)+latencyV1),allSpkV1(:,idx7));%during 2nd stim
    end
    choice=tag_choice;
    Nperm=100;
    %%% using all responsive V1 neurons
    ind_del=mean(V11,2)<1.25*mean(V10,2)|mean(V11,2)<1;%PNAS 2020 criteria
    tempV11=V11;V11(ind_del,:)=[];
    tempV12=V12;V12(ind_del,:)=[];
    nV1=size(V11,1);
    if nV1<3
        continue
    end
    %%% normalize V1
    zV1=zscore([V11 V12]');
    zV11=zV1(1:size(allSpkV1,2),:);
    zV12=zV1(size(allSpkV1,2)+1:end,:);
    V1diff=zV12';
    %%% find 7a belief strength
    z7a1=zscore(a7a1');
    tag=chosentask;
    ind_del=isnan(sum(z7a1,2));
    z7a1(ind_del,:)=[];tag(ind_del)=[];
    try
        [c,err,post,logl,str]=classify(z7a1,z7a1,tag);
        a7aperf=1-err;
        a7aproj= (str(1,2).const + z7a1*str(1,2).linear)';
        d7ap=[diff(a7aproj),nan];
    end

    %========== analyses starts
    nperm=1000;tmp=[nan;nan];

    twsf=[ones(numel(sl1),1),zV11]\sf1';Psf=zV11*twsf(2:end);
    twsl=[ones(numel(sl1),1),zV11]\sl1';Psl=zV11*twsl(2:end);



    usl=unique(sl1);
    n=hist(sl1,usl);
    [~,ind]=sort(n,'descend');

    % sl on sl dimension when sl relevant
    t1=(sl1==usl(ind(1)))&prevReward&chosentask==1;
    t2=(sl1==usl(ind(2)))&prevReward&chosentask==1;
    tmp(1)=classify_balanced([Psl(t1);Psl(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    t1=(sl1==usl(ind(1)))&~prevReward&chosentask==1;
    t2=(sl1==usl(ind(2)))&~prevReward&chosentask==1;
    tmp(2)=classify_balanced([Psl(t1);Psl(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    llr=[llr,tmp];

    % sl on sl dimension when sf relevant
    t1=(sl1==usl(ind(1)))&prevReward&chosentask==2;
    t2=(sl1==usl(ind(2)))&prevReward&chosentask==2;
    tmp(1)=classify_balanced([Psl(t1);Psl(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    t1=(sl1==usl(ind(1)))&~prevReward&chosentask==2;
    t2=(sl1==usl(ind(2)))&~prevReward&chosentask==2;
    tmp(2)=classify_balanced([Psl(t1);Psl(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    llir=[llir,tmp];

    % sl on sf dimension when sl relevant
    t1=(sl1==usl(ind(1)))&prevReward&chosentask==1;
    t2=(sl1==usl(ind(2)))&prevReward&chosentask==1;
    tmp(1)=classify_balanced([Psf(t1);Psf(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    t1=(sl1==usl(ind(1)))&~prevReward&chosentask==1;
    t2=(sl1==usl(ind(2)))&~prevReward&chosentask==1;
    tmp(2)=classify_balanced([Psf(t1);Psf(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    lfr=[lfr,tmp];

    % sl on sf dimension when sf relevant
    t1=(sl1==usl(ind(1)))&prevReward&chosentask==2;
    t2=(sl1==usl(ind(2)))&prevReward&chosentask==2;
    tmp(1)=classify_balanced([Psf(t1);Psf(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    t1=(sl1==usl(ind(1)))&~prevReward&chosentask==2;
    t2=(sl1==usl(ind(2)))&~prevReward&chosentask==2;
    tmp(2)=classify_balanced([Psf(t1);Psf(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    lfir=[lfir,tmp];



    usf=unique(sf1);
    n=hist(sf1,usf);
    [~,ind]=sort(n,'descend');

    % sf on sl dimension when sl relevant
    t1=(sf1==usf(ind(1)))&prevReward&chosentask==1;
    t2=(sf1==usf(ind(2)))&prevReward&chosentask==1;
    tmp(1)=classify_balanced([Psl(t1);Psl(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    t1=(sf1==usf(ind(1)))&~prevReward&chosentask==1;
    t2=(sf1==usf(ind(2)))&~prevReward&chosentask==1;
    tmp(2)=classify_balanced([Psl(t1);Psl(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    flr=[flr,tmp];

    % sf on sl dimension when sf relevant
    t1=(sf1==usf(ind(1)))&prevReward&chosentask==2;
    t2=(sf1==usf(ind(2)))&prevReward&chosentask==2;
    tmp(1)=classify_balanced([Psl(t1);Psl(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    t1=(sf1==usf(ind(1)))&~prevReward&chosentask==2;
    t2=(sf1==usf(ind(2)))&~prevReward&chosentask==2;
    tmp(2)=classify_balanced([Psl(t1);Psl(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    flir=[flir,tmp];

    % sf on sf dimension when sl relevant
    t1=(sf1==usf(ind(1)))&prevReward&chosentask==1;
    t2=(sf1==usf(ind(2)))&prevReward&chosentask==1;
    tmp(1)=classify_balanced([Psf(t1);Psf(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    t1=(sf1==usf(ind(1)))&~prevReward&chosentask==1;
    t2=(sf1==usf(ind(2)))&~prevReward&chosentask==1;
    tmp(2)=classify_balanced([Psf(t1);Psf(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    ffr=[ffr,tmp];

    % sf on sf dimension when sf relevant
    t1=(sf1==usf(ind(1)))&prevReward&chosentask==2;
    t2=(sf1==usf(ind(2)))&prevReward&chosentask==2;
    tmp(1)=classify_balanced([Psf(t1);Psf(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    t1=(sf1==usf(ind(1)))&~prevReward&chosentask==2;
    t2=(sf1==usf(ind(2)))&~prevReward&chosentask==2;
    tmp(2)=classify_balanced([Psf(t1);Psf(t2)],[ones(sum(t1),1);zeros(sum(t2),1)],Nperm);
    ffir=[ffir,tmp];

end

plotlabels.xl='After reward';% row 1,2
plotlabels.yl='After non-reward';% row 3,4
plotlabels.ttl='Decoding relevant feature';
plotlabels.lgd={'relevant SL in SL subspace','relevant SF in SF subspace'};
plotlabels.monkeyidx=monkeyidx;
plot_scatter({[llr,ffr]},plotlabels);

plotlabels.xl='After reward';% row 1,2
plotlabels.yl='After non-reward';% row 3,4
plotlabels.ttl='Decoding irrelevant feature';
plotlabels.lgd={'irrelevant SL in SL subspace','irrelevant SF in SF subspace'};
plotlabels.monkeyidx=monkeyidx;
plot_scatter({llir,ffir},plotlabels);

plotlabels.xl='After reward';% row 1,2
plotlabels.yl='After non-reward';% row 3,4
plotlabels.ttl='Decoding relevant feature';
plotlabels.lgd={'relevant SL in SF subspace','relevant SF in SL subspace'};
plotlabels.monkeyidx=monkeyidx;
plot_scatter({lfr,flr},plotlabels);

plotlabels.xl='After reward';% row 1,2
plotlabels.yl='After non-reward';% row 3,4
plotlabels.ttl='Decoding irrelevant feature';
plotlabels.lgd={'irrelevant SL in SF subspace','irrelevant SF in SL subspace'};
plotlabels.monkeyidx=monkeyidx;
plot_scatter({lfir,flir},plotlabels);
plot_scatter({[lfir,flir]},plotlabels);

plotlabels.cutoff=0.02;
plotlabels.xl='<Certain>-<Uncertain>';
plotlabels.yl='Number of neurons';
plotlabels.ttl='V1 response (z-scored) difference under task certainty';
plot_hist({fr(1,:)-fr(2,:)},plotlabels);

plotlabels.cutoff=0.02;
plotlabels.xl='<Certain>-<Uncertain>';
plotlabels.yl='Number of neurons';
plotlabels.ttl='7a response (z-scored) difference under task certainty';
plot_hist({fr7a(1,:)-fr7a(2,:)},plotlabels);
keyboard




%% human: [figure 1F, only perceptual correct trials]: the longer reaction time, the less certain belief.
rtf=nan(2,length(redfiles));% reward, non-reward
rto=nan(2,length(redfiles));
sodif_ir=nan(2,length(redfiles));
sfdif_ir=nan(2,length(redfiles));
load([Dpath3 '1F_rt.mat'],'ss');
pirsl=[];pirsf=[];%1:after rewarded 2:after unrewarded
Nperm=100;
for idx=1:numel(ss)
    t=[];
    for idx1=1:numel(ss(idx).data)
        if size(ss(idx).data{idx1},1)>0
            t=[t;ss(idx).data{idx1}];
        end
    end
    if size(t,1)<50
        continue
    end
    getIndices_psy
    rtf(:,idx)=[median(rt(logical(prevReward)&chosentask==1&~discrimerror));
        median(rt(~logical(prevReward)&chosentask==1&~discrimerror))];
    rto(:,idx)=[median(rt(logical(prevReward)&chosentask==2&~discrimerror));
        median(rt(~logical(prevReward)&chosentask==2&~discrimerror))];
    %rtf=[rtf,tempf];rto=[rto,tempo];
end

%plotlabels.monkeyidx=monkeyidx;
plotlabels.cutoff=0.00;
plotlabels.norm=1;
plotlabels.array=-600:50:600;
plotlabels.style=1;%0:bars;1:lines
plotlabels.yl='Proportion of participants';
plotlabels.xl='<after reward> - <after non-reward>';
plotlabels.lgd={'freq task','orient task'};% row 3 vs 1, cyan
plotlabels.ttl='Reaction time difference (ms)';
plotlabels.fontsize=20;
[~,hf]=plot_hist({rtf(1,:)-rtf(2,:),rto(1,:)-rto(2,:)},plotlabels);
Fname='h_reaction_time';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])



%% human: [figure 1DE] LMM performance switch cost after 1nr and 2nrs. rew vs. norew [text] summary statistics: performance
load([Dpath3 '1DE3BCS2C_FI.mat']);
pfo=nan(4,numel(ss));pff=nan(4,numel(ss));
% 1: perceptual performance after reward; 2: after 1 non-reward; 3: after 2
% non-rewards; 4. after non-reward
Nperm=100;
% LMM model initialization
perceptualaccuracy=[];
taskcondition=[];%1:loc 2:freq
monkey=[];
session=[];
stimcond=[];
prew=[];%1:rew, 0:norew, -1:single norew, -2: multi norew

for idx=1:numel(ss)
    t=[];
    for idx1=1:numel(ss(idx).data)
        if size(ss(idx).data{idx1},1)>0
            t=[t;ss(idx).data{idx1}];
        end
    end
    if size(t,1)<50
        continue
    end
    getIndices_psy
    if (sum(corso==choice)/sum(choice>2.5&isfinite(corso))<=0.5)||...
            (sum(corsf==choice)/sum(choice<2.5&isfinite(corsf))<=0.5)
        continue % exclude subjects whose performance is below chance
    end

    ppr=circshift(prevReward,1);
    ind1=~prevReward&ppr;
    ind2=~prevReward&~ppr;
    pfo(:,idx)=[sum(corso==choice&prevReward)/sum(choice>2.5&prevReward&isfinite(corso));...
        sum(corso==choice&ind1)/sum(choice>2.5&ind1&isfinite(corso));...
        sum(corso==choice&ind2)/sum(choice>2.5&ind2&isfinite(corso));...
        sum(corso==choice&~prevReward)/sum(choice>2.5&~prevReward&isfinite(corso))];
    pff(:,idx)=[sum(corsf==choice&prevReward)/sum(choice<2.5&prevReward&isfinite(corsf));...
        sum(corsf==choice&ind1)/sum(choice<2.5&ind1&isfinite(corsf));...
        sum(corsf==choice&ind2)/sum(choice<2.5&ind2&isfinite(corsf));...
        sum(corsf==choice&~prevReward)/sum(choice<2.5&~prevReward&isfinite(corsf))];


    perceptualaccuracy=[perceptualaccuracy,pfo(:,idx)',pff(:,idx)'];
    taskcondition=[taskcondition,ones(1,size(pfo,1)),2*ones(1,size(pff,1))];
    session=[session,idx*ones(1,8)];
    prew=[prew,[1,-1,-2,0],[1,-1,-2,0]];
    if any(pfo(:,idx)>1)||any(pff(:,idx)<0.1)||any(isnan(prevReward))
        keyboard
    end
end

T = table(perceptualaccuracy(:), taskcondition(:), session(:), prew(:),...
    'VariableNames', {'Accuracy', 'Task', 'Session', 'pRew'});
ind=T.Task==1&ismember(T.pRew,[1,0]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|Session)');
disp(lme.Coefficients)
ind=T.Task==2&ismember(T.pRew,[1,0]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|Session)');
disp(lme.Coefficients)
ind=ismember(T.pRew,[1,-1]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|Task) + (1|Session)');
disp(lme.Coefficients)
ind=ismember(T.pRew,[1,-2]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|Task) + (1|Session)');
disp(lme.Coefficients)
ind=ismember(T.pRew,[-1,-2]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|Task) + (1|Session)');
disp(lme.Coefficients)

dperf={[pfo(2,:)-pfo(1,:),pff(2,:)-pff(1,:)],[pfo(3,:)-pfo(1,:),pff(3,:)-pff(1,:)]};
signrank([pfo(2,:)-pfo(1,:),pff(2,:)-pff(1,:)],[pfo(3,:)-pfo(1,:),pff(3,:)-pff(1,:)])
plotlabels=[];
plotlabels.color={'b'};
plotlabels.xtl={'after 1 \newlinenon-reward','after 2 \newlinenon-rewards'};
plotlabels.xl='';
plotlabels.yl='Performance change';
plotlabels.ttl='Perceptual performance drop with task uncertainty';
hf=plot_bar(dperf,plotlabels);
hf.CurrentAxes.YLim(2)=0;% make sure the bars start from 0
Fname='h_perf_cost_bar';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

plotlabels.xl='reward';% row 1,3
plotlabels.yl='non-reward';% row 2,4
plotlabels.ttl='Perceptual performance';
plotlabels.lgd={'freq task','orient task'};
hf=plot_scatter({pfso,pfsf},plotlabels);
Fname='h_scatter_perf_cost';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

keyboard

%% human: [figure 3A] feature recall / Working memory, long vs. short delays in relevant and irrelevant. histogram in real units Figure
% first interaction or end value
% explicit session or both
load([Dpath3 '3A_conf.mat']);
errel=[];% 1,3: Freq; 2,4: Orien; 1,2: long; 3,4: short;
erirel=[];% 1,3: Freq; 2,4: Orien; 1,2: long; 3,4: short;
Erel=[];% 1,3: Freq; 2,4: Orien; 1,2: ar; 3,4: anr;
Eirel=[];% 1,3: Freq; 2,4: Orien; 1,2: ar; 3,4: anr;
e_r=[];% 1,3: ar; 2,4: anr; 1,2: long; 3,4: short;
e_ir=[];
subind=[];
for idx=1:numel(ss)
    t=[];
    for idx1=1:numel(ss(idx).data)
        if size(ss(idx).data{idx1},1)>0
            t=[t;ss(idx).data{idx1}];
        end
    end
    if isempty(t)
        continue
    end
    getIndices_psy;
    choice=t.CHOICE;
    cr=t.CHOICER;
    so1=t.SO1';
    sf1=t.SF1';
    eso1=t.ESOev';
    esf1=t.ESFev';
    teso=abs(so1-eso1);
    tesf=abs(sf1-esf1);
    tsk=chosentask;
    long=delay>1000;

    templong=[nanmean(tesf(long&tsk==1));nanmean(teso(long&tsk==2))];
    tempshort=[nanmean(tesf(~long&tsk==1));nanmean(teso(~long&tsk==2))];
    errel=[errel,[templong;tempshort]];

    templong=[nanmean(tesf(long&tsk==2));nanmean(teso(long&tsk==1))];
    tempshort=[nanmean(tesf(~long&task==2));nanmean(teso(~long&tsk==1))];
    erirel=[erirel,[templong;tempshort]];

    tempst=[nmean(tesf(prevReward&tsk==1));nmean(teso(prevReward&tsk==2))];
    tempwk=[nmean(tesf(~prevReward&tsk==1));nmean(teso(~prevReward&tsk==2))];
    Erel=[Erel,[tempst;tempwk]];

    tempst=[nmean(tesf(prevReward&tsk==2));nmean(teso(prevReward&tsk==1))];
    tempwk=[nmean(tesf(~prevReward&task==2));nmean(teso(~prevReward&tsk==1))];
    Eirel=[Eirel,[tempst;tempwk]];
    subind=[subind,idx,idx];

    % 1,3: ar; 2,4: anr; 1,2: long; 3,4: short;
    tlong=[nanmean(tesf(prevReward&long&tsk==1)),nanmean(teso(prevReward&long&tsk==2));...
        nanmean(tesf(~prevReward&long&tsk==1)),nanmean(teso(~prevReward&long&tsk==2));];
    tshort=[nanmean(tesf(prevReward&~long&tsk==1)),nanmean(teso(prevReward&~long&tsk==2));...
        nanmean(tesf(~prevReward&~long&tsk==1)),nanmean(teso(~prevReward&~long&tsk==2));];
    e_r=[e_r,[tlong;tshort]];

    tlong=[nanmean(tesf(prevReward&long&tsk==2)),nanmean(teso(prevReward&long&tsk==1));...
        nanmean(tesf(~prevReward&long&tsk==2)),nanmean(teso(~prevReward&long&tsk==1));];
    tshort=[nanmean(tesf(prevReward&~long&tsk==2)),nanmean(teso(prevReward&~long&tsk==1));...
        nanmean(tesf(~prevReward&~long&tsk==2)),nanmean(teso(~prevReward&~long&tsk==1));];
    e_ir=[e_ir,[tlong;tshort]];
end

plotlabels=[];
plotlabels.xl='After reward';% row 1,3
plotlabels.yl='After non-reward';% row 2,4
plotlabels.ttl='Normalized estimation error';
plotlabels.lgd={'believed relevant','believed irrelevant'};
hf=plot_scatter({[Erel([1,3],:),Erel([2,4],:)],[Eirel([1,3],:),Eirel([2,4],:)]},plotlabels);
Fname='h_scatter_freport';
saveas(hf,[Fpath Fname '.pdf'],'pdf');
savefig(hf,[Fpath Fname '.fig'])



%% human: [figure 3C] irrelevant feature influences choice more after a non-reward
load([Dpath3 '1EF3C_FI.mat']);
pirso=[];pirsf=[];
% 1: perceptual performance after reward; 2: after 1 non-reward; 3: after 2 non-rewards;
Nperm=100;
for idx=1:numel(ss)
    t=[];
    for idx1=1:numel(ss(idx).data)
        if size(ss(idx).data{idx1},1)>0
            t=[t;ss(idx).data{idx1}];
        end
    end
    if size(t,1)<50
        continue
    end
    getIndices_psy
    if (sum(corso==choice)/sum(choice>2.5&isfinite(corso))<=0.5)||...
            (sum(corsf==choice)/sum(choice<2.5&isfinite(corsf))<=0.5)
        continue % exclude subjects whose performance is below chance
    end
    sldiff=t.DSF';
    sfdiff=t.DSO';
    tmp=nan(4,4);
    for idx=3:4
        temp=nan(2,Nperm);
        for idx1=1:Nperm
            %%% downsample so that previously rewarded vs. non-rewarded
            %%% have equal trial numbers
            pR=false(size(prevReward));
            try
                indrew=randsample(find(prevReward),sum(~prevReward));
            catch
                %disp('rewarded<unrewarded')
                indrew=randsample(find(prevReward),sum(~prevReward),1);
            end
            pR(indrew)=true;
            temp(1,idx1)=sum(choice==idx&sldiff<0&pR);
            temp(2,idx1)=sum(choice==idx&sldiff>0&pR);
        end
        tmp(1:2,idx)=nanmean(temp,2);
        tmp(3,idx)=sum(choice==idx&sldiff<0&~prevReward);
        tmp(4,idx)=sum(choice==idx&sldiff>0&~prevReward);
    end
    for idx=1:2
        temp=nan(2,Nperm);
        for idx1=1:Nperm
            %%% downsample
            pR=false(size(prevReward));
            try
                indrew=randsample(find(prevReward),sum(~prevReward));
            catch
                %disp('rewarded<unrewarded')
                indrew=randsample(find(prevReward),sum(~prevReward),1);
            end
            pR(indrew)=true;
            temp(1,idx1)=sum(choice==idx&sfdiff<0&pR);
            temp(2,idx1)=sum(choice==idx&sfdiff>0&pR);
        end
        tmp(1:2,idx)=nanmean(temp,2);
        tmp(3,idx)=sum(choice==idx&sfdiff<0&~prevReward);
        tmp(4,idx)=sum(choice==idx&sfdiff>0&~prevReward);
    end
    coh=[max(tmp(1:2,:))./(tmp(1,:)+tmp(2,:));max(tmp(3:4,:))./(tmp(3,:)+tmp(4,:))];
    pirso=[pirso,coh(:,1:2)];
    pirsf=[pirsf,coh(:,3:4)];
end

plotlabels.cutoff=0.02;
plotlabels.norm=1;
plotlabels.style=0;
plotlabels.array=-50:10:50;
plotlabels.xl='<after reward> - <after non-reward>';
plotlabels.yl='Proportion of all conditions and subjects';
plotlabels.ttl='Predicting choice with irrelevant feature (%)';
hf=plot_hist({[(pirsf(1,:)-pirsf(2,:))*100,(pirso(1,:)-pirso(2,:))*100]},plotlabels);
Fname='h_irr_choice_hist';
saveas(hf,[Fpath Fname '.pdf'],'pdf');
savefig(hf,[Fpath Fname '.fig'])
keyboard

%% monkey: [figure 1E, S2C, confusion matrix, LMM version of performance switch cost after 1nr and 2nrs]  hierarchical bootstrapping within session, no task switch on current trial, normalize by stim before choice performance switch cost after 1nr and 2nrs. rew vs. norew, scatter and histogram; confusion matrix; [text] summary statistics: performance
perfsl=[];perfsf=[];% 1: perceptual performance after reward; 2: after 1 non-reward; 3: after 2 non-rewards;
cmall={zeros(4,4),zeros(4,4);zeros(4,4),zeros(4,4)};
c=1:4;cl={'Freq.\newlineincrease','Freq.\newlinedecrease','Loc.\newlineleft-shift','Loc.\newlineright-shift'};
xl='Chosen';yl='Shown';
cmap=[[0:0.01:1;0:0.01:1;ones(1,101)],...
    [ones(1,101);ones(1,101);1:-0.01:0]]';
niter=1000;
cmlim=[0.1,0.9];
dcmlim=[-0.1,0.1];
intf=cell(1,2);

% LMM model initialization
perceptualaccuracy=[];
taskcondition=[];%1:loc 2:freq
monkey=[];
session=[];
stimcond=[];
prew=[];%1:rew, 0:norew, -1:single norew, -2: multi norew

for idx6=1:length(redfiles)
    if contains(redfiles(max([1,idx6-1])).name,'FO')&~contains(redfiles(idx6).name,'GH')
        monkeyidx=[size(perfsl,2),size(perfsf,2)];
    end
    if contains(redfiles(idx6).name,'FO')
        mi=1;
    elseif contains(redfiles(idx6).name,'GH')
        mi=2;
    else
        keyboard
        disp('who this?')
    end
    redfiles(idx6).name
    load([redfiles(idx6).folder filesep redfiles(idx6).name],'tag*','ts*');
    if numel(tag_choice)<480
        continue;
    end
    getIndices

    pnr=(~prevReward)&(~iSwitch);
    pr=prevReward;
    ctask=chosentask;
    choice=tag_choice;
    [cond,~,cond_idx] = unique([corsf;corsl;pr;ctask]','rows');
    nt=hist(cond_idx,unique(cond_idx));

    nsamp=ceil(min(nt(~logical(cond(:,3)))));
    temp=zeros(4,4);
    for idx=1:niter
        ind=[];
        for idx0=find(cond(:,3))'
            ind=[ind;datasample(find(cond_idx==idx0),nsamp)];
        end
        temp=temp+confusionmat([corsf(ind),corsl(ind)],[choice(ind),choice(ind)]);
    end
    cmo=temp;
    cmo([1,2],:)=cmo([1,2],:)./sum(cmo([1,2],:)); 
    cmo([3,4],:)=cmo([3,4],:)./sum(cmo([3,4],:));
    intf{mi}=[intf{mi},[cmo(1,3)+cmo(2,4)-cmo(2,3)-cmo(1,4),cmo(3,1)+cmo(4,2)-cmo(3,2)-cmo(4,1)]];
    % normalize by each stim change
    %cmr=temp./sum(temp,2)*2;
    % normalize by each choice
    temp([1,2],:)=temp([1,2],:)./sum(temp([1,2],:)); 
    temp([3,4],:)=temp([3,4],:)./sum(temp([3,4],:)); 
    cmr=temp; 
    
    nsamp=ceil(min(nt(logical(~cond(:,3)))));
    temp=zeros(4,4);
    for idx=1:niter
        ind=[];
        for idx0=find(~cond(:,3))'
            ind=[ind;datasample(find(cond_idx==idx0),nsamp)];
        end
        temp=temp+confusionmat([corsf(ind),corsl(ind)],[choice(ind),choice(ind)]);
    end

    cmo=temp;
    cmo([1,2],:)=cmo([1,2],:)./sum(cmo([1,2],:)); 
    cmo([3,4],:)=cmo([3,4],:)./sum(cmo([3,4],:));
    intf{mi}=[intf{mi},[cmo(1,3)+cmo(2,4)-cmo(2,3)-cmo(1,4),cmo(3,1)+cmo(4,2)-cmo(3,2)-cmo(4,1)]];
    if mi>2
        keyboard
    end
    % normalize by each stim change
    %cmnr=temp./sum(temp,2)*2;
    % normalize by each choice
    temp([1,2],:)=temp([1,2],:)./sum(temp([1,2],:)); 
    temp([3,4],:)=temp([3,4],:)./sum(temp([3,4],:)); 
    cmnr=temp;

    %if nsamp>10
        cmall{1,mi}=cmall{1,mi}+cmr;
        cmall{2,mi}=cmall{2,mi}+cmnr;
    %end
    
    % example session plot
    % if contains(redfiles(idx6).name,'190305')
    %     % every session plot below
    %     hp=subplot(1,3,1);
    %     imagesc(cmr);
    %     clim(cmlim);
    %     %colormap(hp,flipud(gray));
    %     colormap(hp,cmap)
    %     hp.XTick=c;
    %     hp.YTick=c;
    %     hp.XTickLabel=cl;
    %     hp.YTickLabel=cl;
    %     hp.XLabel.String=xl;
    %     hp.YLabel.String=yl;
    %     hp.Title.String='High task certainty';
    %     colorbar(hp)
    % 
    % 
    %     hp=subplot(1,3,2);
    %     imagesc(cmnr);
    %     clim(cmlim);
    %     %colormap(hp,flipud(gray));
    %     colormap(hp,cmap)   
    %     hp.XTick=c;
    %     hp.YTick=c;
    %     hp.XTickLabel=cl;
    %     hp.YTickLabel=cl;
    %     hp.XLabel.String=xl;
    %     hp.YLabel.String=yl;
    %     hp.Title.String='Low task certainty';
    %     colorbar(hp)
    % 
    %     tmp=cmnr-cmr;
    %     hp=subplot(1,3,3);
    %     imagesc(tmp);
    %     colormap(hp,cmap) 
    %     clim(dcmlim)
    %     hp.XTick=c;
    %     hp.YTick=c;
    %     hp.XTickLabel=cl;
    %     hp.YTickLabel=cl;
    %     hp.XLabel.String=xl;
    %     hp.YLabel.String=yl;
    %     hp.Title.String='Difference';
    %     colorbar(hp)
    % 
    % 
    %     % Fname=['m_normcm_hbs_' redfiles(idx6).name];
    %     % saveas(hf,[Fpath Fname '.svg'],'svg');
    %     % savefig(hf,[Fpath Fname '.fig'])
    % end


    ppr=circshift(prevReward,1);
    %indnr=~prevReward&ppr&~iSwitch;
    ind1=~prevReward&ppr&~iSwitch;
    ind2=~prevReward&~ppr&~iSwitch;

    dsl=unique(abs(sldiff));
    for idx=1:numel(dsl)
        ind=abs(sldiff)==dsl(idx);
        if dsl(idx)==0
            continue
        end        
        indc=ind&((sldiff<0&tag_choice==3)|(sldiff>0&tag_choice==4));
        if sum(ind&~prevReward&chosentask==1)>10
            temp=[sum(indc&prevReward)/sum(ind&prevReward&chosentask==1);...
                sum(indc&ind1)/sum(ind&ind1&chosentask==1);...
                sum(indc&ind2)/sum(ind&ind2&chosentask==1);...
                sum(indc&~prevReward)/sum(ind&~prevReward&chosentask==1)];
            perfsl=[perfsl,temp];
            perceptualaccuracy=[perceptualaccuracy,temp'];
            taskcondition=[taskcondition,ones(size(temp'))];
            monkey=[monkey,mi*ones(size(temp'))];
            session=[session,idx6*ones(size(temp'))];
            stimcond=[stimcond,idx*ones(size(temp'))];
            prew=[prew,[1,-1,-2,0]];
        end
    end
    dsf=unique(abs(sfdiff));
    for idx=1:numel(dsf)
        ind=abs(sfdiff)==dsf(idx);
        if dsf(idx)==0
            continue
        end
        indc=ind&((sfdiff<0&tag_choice==2)|(sfdiff>0&tag_choice==1));
        if sum(ind&~prevReward&chosentask==2)>10
            temp=[sum(indc&prevReward)/sum(ind&prevReward&chosentask==2);...
                sum(indc&ind1)/sum(ind&ind1&chosentask==2);...
                sum(indc&ind2)/sum(ind&ind2&chosentask==2);...
                sum(indc&~prevReward)/sum(ind&~prevReward&chosentask==2)];
            perfsf=[perfsf,temp];
            perceptualaccuracy=[perceptualaccuracy,temp'];
            taskcondition=[taskcondition,2*ones(size(temp'))];
            monkey=[monkey,mi*ones(size(temp'))];
            session=[session,idx6*ones(size(temp'))];
            stimcond=[stimcond,idx*ones(size(temp'))];
            prew=[prew,[1,-1,-2,0]];
        end
    end
end

T = table(perceptualaccuracy(:), taskcondition(:), monkey(:), session(:), stimcond(:), prew(:),...
    'VariableNames', {'Accuracy', 'Task', 'Monkey', 'Session', 'Stimulus', 'pRew'});
T.MonkeySession = categorical(strcat(string(T.Monkey), "_", string(T.Session))); % this is a workaround for a Matlab weirdness
ind=T.Task==1&ismember(T.pRew,[1,0]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|MonkeySession) + (1|Stimulus)');
disp(lme.Coefficients)
ind=T.Task==2&ismember(T.pRew,[1,0]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|MonkeySession) + (1|Stimulus)');
disp(lme.Coefficients)
ind=ismember(T.pRew,[1,-1]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|Task) + (1|MonkeySession) + (1|Stimulus)');
disp(lme.Coefficients)
ind=ismember(T.pRew,[1,-2]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|Task) + (1|MonkeySession) + (1|Stimulus)');
disp(lme.Coefficients)
ind=ismember(T.pRew,[-1,-2]);
lme = fitlme(T(ind,:), 'Accuracy ~ pRew + (1|Task) + (1|MonkeySession) + (1|Stimulus)');
disp(lme.Coefficients)

plotlabels=[];
plotlabels.cutoff=0.03;
plotlabels.norm=1;
plotlabels.style=1;
plotlabels.array=-1:0.05:1;
plotlabels.xl='Overall direction of interference';
plotlabels.yl='Proportion of all subjects';
plotlabels.ttl='Across session ideosyncracy for feature interference';
plotlabels.lgd={'Monkey F','Monkey G'};
plotlabels.color={'r','b'};
% plot_hist({(pirsf(1,:)-pirsf(2,:))*100,(pirso(1,:)-pirso(2,:))*100},plotlabels);
plotlabels.test0=false;
[nf,hf]=plot_hist(intf,plotlabels);
Fname='m_idiosyncracy_hist';
saveas(hf,[Fpath Fname '.pdf'],'pdf');
savefig(hf,[Fpath Fname '.fig'])
keyboard




plotlabels=[];
% data2=[nanmean(perfsl(2,:)-perfsl(1,:)),nanmean(perfsl(3,:)-perfsl(1,:)),...
%     nanmean(perfsf(2,:)-perfsf(1,:)),nanmean(perfsf(3,:)-perfsf(1,:))];
data2={perfsl(2,:)-perfsl(1,:),perfsl(3,:)-perfsl(1,:),...
    perfsf(2,:)-perfsf(1,:),perfsf(3,:)-perfsf(1,:)}; % separate two features
plotlabels.xtl={'SL after 1\newline non-rewards','SL after 2\newline non-rewards',...
    'SF after 1\newline non-rewards','SF after 2\newline non-rewards',};
data3={[perfsl(2,:)-perfsl(1,:),perfsf(2,:)-perfsf(1,:)],...
    [perfsl(3,:)-perfsl(1,:),perfsf(3,:)-perfsf(1,:)]}; % merge two features
signrank([perfsl(2,:)-perfsl(1,:),perfsf(2,:)-perfsf(1,:)],...
    [perfsl(3,:)-perfsl(1,:),perfsf(3,:)-perfsf(1,:)])
plotlabels.color={'b'};
plotlabels.xl='';
plotlabels.yl='Performance change';
plotlabels.xtl={'After 1\newline non-reward','After 2\newline non-rewards'};
plotlabels.ttl='Perceptual performance drop with task uncertainty';
hf=plot_bar(data3,plotlabels);
hf.CurrentAxes.YLim(2)=0;% make sure the bars start from 0
Fname='m_perf_cost_bar';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])
keyboard

hf=figure;hf.Position=[0 0 700 1000];
c=1:4;cl={'Freq.\newlineincrease','Freq.\newlinedecrease','Loc.\newlineleft-shift','Loc.\newlineright-shift'};
xl='Chosen';yl='Shown';
% tmpr=cmall{1}./sum(cmall{1},2);
% tmpnr=cmall{2}./sum(cmall{2},2);
    cmap=[[0:0.01:1;0:0.01:1;ones(1,101)],...
        [ones(1,101);ones(1,101);1:-0.01:0]]';
for mi=1:2
    temp=cell(1,2);
    for ri=1:2
        tmp=cmall{ri,mi};
        %tmp=tmp./sum(tmp,2)*2;
        % nf=tmp(:,1)+tmp(:,2);nl=tmp(:,3)+tmp(:,4);
        % tmp=tmp./[nf,nf,nl,nl];
        nf=tmp(1,:)+tmp(2,:);nl=tmp(3,:)+tmp(4,:);
        temp{ri}=tmp./[nf;nf;nl;nl];
        hp=subplot(3,2,(ri-1)*2+mi);
        imagesc(temp{ri});
        clim(cmlim)
        %colormap(flipud(gray));
        colormap(hp,cmap)
        hp.XTick=c;
        hp.YTick=c;
        hp.XTickLabel=cl;
        hp.YTickLabel=cl;
        hp.XLabel.String=xl;
        hp.YLabel.String=yl;
        colorbar(hp)
    end
    tmp=temp{2}-temp{1};
    hp=subplot(3,2,4+mi);
    imagesc(tmp);
    %cmap=[0:0.01:1;0:0.01:1;1:-0.01:0]';
    clim(dcmlim/2)
    colormap(hp,cmap)
    hp.XTick=c;
    hp.YTick=c;
    hp.XTickLabel=cl;
    hp.YTickLabel=cl;
    hp.XLabel.String=xl;
    hp.YLabel.String=yl;
    hp.Title.String='Difference';
    colorbar(hp)
end

Fname='m_normcm_hbs_rnr';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])
keyboard

% perfFO=[perfsl(:,1:monkeyidx(1)),perfsf(:,1:monkeyidx(2))];
% perfGH=[perfsl(:,monkeyidx(1)+1:end),perfsf(:,monkeyidx(2)+1:end)];
plotlabels.xl='After reward';% row 1,2
plotlabels.yl='After non-reward';% row 3,4
plotlabels.ttl='Perceptual performance for same stimulus conditions';
plotlabels.lgd={'SL','SF'};
%plot_scatter({perfFO,perfGH},plotlabels);
plotlabels.monkeyidx=monkeyidx;
plot_scatter({perfsl(1:2,:),perfsf(1:2,:)},plotlabels);

disp(['average perceptual performance ', num2str(nanmean([perfsl(:);perfsf(:)]))])
keyboard


%% monkey:[figure S1AB, 1D] task error types, aligned to task change, [monkey, ideal observer] x [reward rate, perceptual performance] 
Nperm=1;
%redfiles=[redfiles;redfiles0];
nfa=zeros(3,2);% false alarm. columns: task error count, total trial count
nms=zeros(3,2);% miss. rows: Forrest, Ghost, Ideal
rr_mod=zeros(0,7);% baseline corrected reward rate from 0 to 6 trials since task switch (i.e. switch happens between 0 and 1)
pp_mod=zeros(0,7);% baseline corrected perceptual performance from 0 to 6 trials since switch 
rr_mon=zeros(0,7);% monkey
pp_mon=zeros(0,7);% monkey
perf_B=nan(4,length(redfiles));
blocsiz=nan(2,length(redfiles));
delay=nan(1,length(redfiles));
hitR=nan(3,length(redfiles));
falR=nan(3,length(redfiles));
perfS=nan(4,length(redfiles));% 1,2: d' v1-scrambled; 3,4: auroc v1-scrambled
valid=zeros(1,length(redfiles));
rs=nan(1,length(redfiles));% proportion of switches happened after a reward
nV1=nan(1,length(redfiles));
tn=nan(1,length(redfiles));
beliefSwitch=nan(4,length(redfiles));
obl=40;
or=[];onr=[];
for idx6=1:length(redfiles)
    %sesname='reduced_main_GH2020201task_reduce_0005.mat';
    sesname=redfiles(idx6).name
    if contains(sesname,'FO')
        mind=1;
    elseif contains(sesname,'GH')
        mind=2;
    end
    load([redfiles(idx6).folder filesep redfiles(idx6).name],'all*','tag*','ts*');
    tn(idx6)=numel(tag_choice);
    if numel(tag_choice)>481
        valid(idx6)=1;
    else
        continue;
    end
    getIndices;
    rs(idx6)=sum(prevReward&iSwitch)/sum(iSwitch);
    itc=[1,find(taskChange),numel(taskChange)+1];
    for idx=1:numel(itc)-1
        tempind=itc(idx):itc(idx+1)-1;
        rewind=find(rewarded(tempind),1,'first');
        if isempty(rewind)
            nms(mind,2)=nms(mind,2)+numel(tempind);
            nms(mind,1)=nms(mind,1)+sum(taskerror(tempind));
        else
            nms(mind,2)=nms(mind,2)+rewind;
            nms(mind,1)=nms(mind,1)+sum(taskerror(itc(idx):itc(idx)-1+rewind));
            nfa(mind,2)=nfa(mind,2)+itc(idx+1)-itc(idx)-rewind;
            nfa(mind,1)=nfa(mind,1)+sum(taskerror(itc(idx)+rewind-1:itc(idx+1)-1));
        end
    end

    
    %%%%%%%%%% ideal observer model (with monkey trial history)
    % get psychometric information
    dslval=unique(abs(sldiff));
    dsfval=unique(abs(sfdiff));
    dsl=[-fliplr(unique(abs(sldiff))) unique(abs(sldiff))];
    dsf=[-fliplr(unique(abs(sfdiff))) unique(abs(sfdiff))];
    errsl=nan(size(dslval));
    for idx=1:numel(dslval)
        ind=abs(sldiff)==dslval(idx)&chosentask==1;
        errsl(idx)=sum(discrimerror(ind))/sum(ind);
    end
    errsf=nan(size(dsfval));
    for idx=1:numel(dsfval)
        ind=abs(sfdiff)==dsfval(idx)&chosentask==2;
        errsf(idx)=sum(discrimerror(ind))/sum(ind);
    end
    conf=nan(size(task));
    [~,caid]=max(abs(sldiff(chosentask==1))==dslval');
    conf(chosentask==1)=1-errsl(caid);
    [~,caid]=max(abs(sfdiff(chosentask==2))==dsfval');
    conf(chosentask==2)=1-errsf(caid);
    ppb=conf;
    ppb(ppb<0.5)=1-ppb(ppb<0.5);% monkey baseline perceptual performance of the whole session
    conf(discrimerror)=1-conf(discrimerror);
    rrb=sum(rewarded)/numel(rewarded)*ones(size(rewarded)); % monkey flat baseline reward rate of the whole session
    ind_change=find(taskChange);
    for idx=1:numel(ind_change)
        if ind_change(idx)<2||ind_change(idx)>numel(task)-5
            continue
        end
        indas=ind_change(idx)-1:ind_change(idx)+5;
        rr_mon=[rr_mon;rewarded(indas)-rrb(indas)];
        pp_mon=[pp_mon;1-discrimerror(indas)-ppb(indas)];
    end
    switchNext=circshift(iSwitch,-1);

    for idx0=1:Nperm
        %%% simulation of optimal choices
        nb=40;
        pstal=1-1/nb;pstap=1-1/nb;
        psl=[fliplr(errsl) 1-errsl];
        psf=[fliplr(errsf) 1-errsf];
        psl(isnan(psl))=0.5;% just so there is no nan
        psf(isnan(psf))=0.5;
        switchNextM=nan(size(task));
        choiceM=nan(size(task));
        rewardedM=nan(size(task));
        ppbM=nan(size(task));
        chosentaskM=nan(1,numel(task)+1);chosentaskM(1)=1;
        conf=nan(size(task));
        for idx=1:numel(task)
            % assign choices
            if chosentaskM(idx)==1
                ptemp=nanmean(psl(sldiff(idx)==dsl'));
                flag=rand<ptemp;
                choiceM(idx)=3+flag;
            else
                ptemp=nanmean(psf(sfdiff(idx)==dsf'));
                flag=rand<ptemp;
                choiceM(idx)=2-flag;
            end
            ppbM(idx)=max(ptemp,1-ptemp);
            conf(idx)=1-flag-ptemp*(-1)^flag;
            rewardedM(idx)=choiceM(idx)==correctchoice(idx);
            % update belief
            if rewardedM(idx) % if rewarded on this trial
                pstal=1-1/nb;
                pstap=1-1/nb;
            else % if not rewarded on this trial 
                pstal=pstal*(1-conf(idx));
                pstap=pstap*(1-1/nb)+(1-pstap)/nb;
            end
            postdiff=pstal*pstap-(1-pstal)*(1-pstap);
            switchNextM(idx)=postdiff<0;
            % switch sign if decide to switch
            if switchNextM(idx)
                pstal=1-pstal; pstap=1-pstap;
                chosentaskM(idx+1)=3-chosentaskM(idx);
            else
                chosentaskM(idx+1)=chosentaskM(idx);
            end
        end
        chosentaskM=chosentaskM(1:numel(task));
        ind_switchM=1+find(switchNextM);
        rrbM=sum(rewardedM)/numel(rewardedM)*ones(size(rewardedM));
        discrimerrorM=zeros(size(task));
        discrimerrorM((choiceM+corsf==3)|(choiceM+corsl==7))=1;
        discrimerrorM((sldiff==0&chosentaskM==1)|(sfdiff==0&chosentaskM==2))=0;
        % align all task change events
        for idx=1:numel(ind_change)
            if ind_change(idx)<2||ind_change(idx)>numel(task)-5
                continue
            end
            indas=ind_change(idx)-1:ind_change(idx)+5;
            rr_mod=[rr_mod;rewardedM(indas)-rrbM(indas)];
            pp_mod=[pp_mod;1-discrimerrorM(indas)-ppbM(indas)];
        end
        % divide false alarm and miss in task change detection
        taskerrorM=chosentaskM~=task;
        itc=[1,find(taskChange),numel(taskChange)+1];
        mind=3;
        for idx=1:numel(itc)-1
            tempind=itc(idx):itc(idx+1)-1;
            rewind=find(rewardedM(tempind),1,'first');
            if isempty(rewind)
                nms(mind,2)=nms(mind,2)+numel(tempind);
                nms(mind,1)=nms(mind,1)+sum(taskerror(tempind));
            else
                nms(mind,2)=nms(mind,2)+rewind;
                nms(mind,1)=nms(mind,1)+sum(taskerrorM(itc(idx):itc(idx)-1+rewind));
                nfa(mind,2)=nfa(mind,2)+itc(idx+1)-itc(idx)-rewind;
                nfa(mind,1)=nfa(mind,1)+sum(taskerrorM(itc(idx)+rewind-1:itc(idx+1)-1));
            end
        end
    end
end
hf=figure;hb=bar([nms(:,1)./nms(:,2),nfa(:,1)./nfa(:,2)], GroupWidth=0.8);
ylabel('Rate of occurence')
xticklabels({'Monkey F','Monkey G','Ideal observer'})
legend({'Misses','False alarms'})
hb(1).BarWidth=1;hb(2).BarWidth=1;
Fname='mm_taskError';
    saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])
keyboard


figure;bar([nms(:,1)./(nms(:,1)+nfa(:,1))])
plotlabels=[];
data2={}; % separate two features
plotlabels.xtl={'SL after 1\newline non-rewards','SL after 2\newline non-rewards',...
    'SF after 1\newline non-rewards','SF after 2\newline non-rewards',};
data3={[perfsl(2,:)-perfsl(1,:),perfsf(2,:)-perfsf(1,:)],...
    [perfsl(3,:)-perfsl(1,:),perfsf(3,:)-perfsf(1,:)]}; % merge two features
signrank([perfsl(2,:)-perfsl(1,:),perfsf(2,:)-perfsf(1,:)],...
    [perfsl(3,:)-perfsl(1,:),perfsf(3,:)-perfsf(1,:)])
plotlabels.color={'b'};
plotlabels.xl='';
plotlabels.yl='Performance change';
plotlabels.xtl={'After 1\newline non-reward','After 2\newline non-rewards'};
plotlabels.ttl='Perceptual performance drop with task uncertainty';
hf=plot_bar(data3,plotlabels);
hf.CurrentAxes.YLim(2)=0;% make sure the bars start from 0
Fname='m_perf_cost_bar';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

ste_rr_mod=ste(rr_mod);
ste_pp_mod=ste(pp_mod);

plotlabels=[];
plotlabels.xl='Trials from rule change';
plotlabels.yl='Reward rate change';
plotlabels.ttl='Reward rate drops following rule change for monkeys and ideal observer';
plotlabels.lgd={'Monkey','Ideal observer'};
plotlabels.color={'r','b'};
plotlabels.xvals=-1:5;
hf=plot_trace({rr_mon,[m_rr_mod;ste_rr_mod]},plotlabels);
Fname='mm_reward_rate';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

plotlabels.yl='Perceptual performance change';
plotlabels.ttl='Perceptual performance drops following rule change for monkeys';
hf=plot_trace({pp_mon,[m_pp_mod;ste_pp_mod]},plotlabels);
Fname='mm_perceptual_performance';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])

keyboard

%% human: [figure 3B, S2C] confusion matrix, idiosyncrasy
load([Dpath3 '1DE3BCS2C_FI.mat']);
cmall={zeros(4,4),zeros(4,4)};
%hf=figure;hf.Position=[0 0 1700 400];
c=1:4;cl={'Freq.\newlineincrease','Freq.\newlinedecrease','Ori.\newlineCW','Ori.\newlineCCW'};
xl='Chosen';yl='Shown';
intf=[];
%cmap=[0:0.01:1;0:0.01:1;1:-0.01:0]';
cmap=[[0:0.01:1;0:0.01:1;ones(1,101)],...
    [ones(1,101);ones(1,101);1:-0.01:0]]';
niter=1000;
cmlim=[0.1,0.9];
dcmlim=[-0.15,0.15];
for idx=1:numel(ss)
    t=[];
    for idx1=1:numel(ss(idx).data)
        if size(ss(idx).data{idx1},1)>0
            t=[t;ss(idx).data{idx1}];
        end
    end
    if size(t,1)<50
        continue
    end
    getIndices_psy
    if (sum(corso==choice)/sum(choice>2.5&isfinite(corso))<=0.5)||...
            (sum(corsf==choice)/sum(choice<2.5&isfinite(corsf))<=0.5)
        continue % exclude subjects whose performance is below chance
    end
    sldiff=t.DSF';
    sfdiff=t.DSO';
    pr=prevReward;
    ctask=chosentask;
    %choice=tag_choice;
    [cond,~,cond_idx] = unique([corsf;corso;pr;ctask]','rows');
    nt=hist(cond_idx,unique(cond_idx));
    nt(isnan(cond(:,1)+cond(:,2)))=nan;
    nsamp=ceil(nanmin(nt(~logical(cond(:,3)))));
    temp=zeros(4,4);
    for idx1=1:niter
        ind=[];
        for idx0=find(cond(:,3)&~isnan(cond(:,1)+cond(:,2)))'
            ind=[ind;datasample(find(cond_idx==idx0),nsamp)];
        end
        temp=temp+confusionmat([corsf(ind),corso(ind)],[choice(ind),choice(ind)]);
    end

    % normalize by each stim change
    %cmr=temp./sum(temp,2)*2;
    % normalize by each choice
    temp([1,2],:)=temp([1,2],:)./sum(temp([1,2],:)); 
    temp([3,4],:)=temp([3,4],:)./sum(temp([3,4],:)); 
    cmr=temp; 
    
    nsamp=ceil(min(nt(logical(~cond(:,3)))));
    temp=zeros(4,4);
    for idx1=1:niter
        ind=[];
        for idx0=find(~cond(:,3)&~isnan(cond(:,1)+cond(:,2)))'
            ind=[ind;datasample(find(cond_idx==idx0),nsamp)];
        end
        temp=temp+confusionmat([corsf(ind),corso(ind)],[choice(ind),choice(ind)]);
    end
    % normalize by each stim change
    %cmnr=temp./sum(temp,2)*2;
    % normalize by each choice
    temp([1,2],:)=temp([1,2],:)./sum(temp([1,2],:)); 
    temp([3,4],:)=temp([3,4],:)./sum(temp([3,4],:)); 
    cmnr=temp;


    cmall{1}=cmall{1}+cmr;
    cmall{2}=cmall{2}+cmnr;

    cmo=confusionmat([corsf,corso],[choice,choice]);
    cmo([1,2],:)=cmo([1,2],:)./sum(cmo([1,2],:)); 
    cmo([3,4],:)=cmo([3,4],:)./sum(cmo([3,4],:));
    
    intf=[intf,[cmo(1,3)+cmo(2,4)-cmo(2,3)-cmo(1,4);cmo(3,1)+cmo(4,2)-cmo(3,2)-cmo(4,1)]];
    
    if idx==105
        intf(:,end)
    end

    % cherry picked example session plot
    %if contains(redfiles(idx).name,'190305')
        %intf(:,end)
        % every session plot below
        % hp=subplot(1,3,1);
        % %cmr(:,[3,4])=cmr(:,[4,3]);
        % %cmr([3,4],:)=cmr([4,3],:);
        % imagesc(cmr);
        % clim(cmlim);
        % %colormap(hp,flipud(gray));
        % colormap(hp,cmap)
        % hp.XTick=c;
        % hp.YTick=c;
        % hp.XTickLabel=cl;
        % hp.YTickLabel=cl;
        % hp.XLabel.String=xl;
        % hp.YLabel.String=yl;
        % hp.Title.String='High task certainty';
        % colorbar(hp)
        % 
        % 
        % hp=subplot(1,3,2);
        % %cmnr(:,[3,4])=cmnr(:,[4,3]);
        % %cmnr([3,4],:)=cmnr([4,3],:);
        % imagesc(cmnr);
        % clim(cmlim);
        % %colormap(hp,flipud(gray));
        % colormap(hp,cmap)   
        % hp.XTick=c;
        % hp.YTick=c;
        % hp.XTickLabel=cl;
        % hp.YTickLabel=cl;
        % hp.XLabel.String=xl;
        % hp.YLabel.String=yl;
        % hp.Title.String='Low task certainty';
        % colorbar(hp)
        % 
        % tmp=cmnr-cmr;
        % hp=subplot(1,3,3);
        % imagesc(tmp);
        % colormap(hp,cmap) 
        % clim(dcmlim)
        % hp.XTick=c;
        % hp.YTick=c;
        % hp.XTickLabel=cl;
        % hp.YTickLabel=cl;
        % hp.XLabel.String=xl;
        % hp.YLabel.String=yl;
        % hp.Title.String='Difference';
        % colorbar(hp)
        % 
        % 
        % Fname=['h_normcm_' num2str(idx)];
        % saveas(hf,[Fpath Fname '.svg'],'svg');
        % savefig(hf,[Fpath Fname '.fig'])
    %end

end

plotlabels=[];
plotlabels.cutoff=0.03;
plotlabels.norm=1;
plotlabels.style=0;
plotlabels.array=-0.6:0.05:0.6;
plotlabels.xl='Overall direction of interference';
plotlabels.yl='Proportion of all subjects';
plotlabels.ttl='Across participant ideosyncracy for feature interference';
% plotlabels.lgd={'Task A choice on feature B','Task B choice on feature A'};
plotlabels.color={[0.5,0.5,0.5]};
% plot_hist({(pirsf(1,:)-pirsf(2,:))*100,(pirso(1,:)-pirso(2,:))*100},plotlabels);
plotlabels.test0=false;
[nf,hf]=plot_hist({intf(:)},plotlabels);
Fname='h_idiosyncracy_hist';
saveas(hf,[Fpath Fname '.pdf'],'pdf');
savefig(hf,[Fpath Fname '.fig'])
keyboard





%% human: [figure 1D] performance switch cost after 1nr and 2nrs. rew vs. norew [text] summary statistics: performance
load([Dpath3 '1DE3BCS2C_FI.mat']);
pfo=nan(3,numel(ss));pff=nan(3,numel(ss));
% 1: perceptual performance after reward; 2: after 1 non-reward; 3: after 2 non-rewards;
Nperm=100;
for idx=1:numel(ss)
    ind=find(ismember(ss(idx).type,[3,4,7]));%Bonus 3.4.7
    t=[];
    if ~any(ind)
        continue
    else
        for idx1=1:numel(ind)
            if size(ss(idx).data{ind(idx1)},1)>0

                t=[t;ss(idx).data{ind(idx1)}];
            end
        end
    end
    if size(t,1)<50
        continue
    end
    getIndices_psy
    if (sum(corso==choice)/sum(choice>2.5&isfinite(corso))<=0.5)||...
            (sum(corsf==choice)/sum(choice<2.5&isfinite(corsf))<=0.5)
        continue % exclude subjects whose performance is below chance
    end

    ppr=circshift(prevReward,1);
    ind1=~prevReward&ppr;
    ind2=~prevReward&~ppr;
    pfo(:,idx)=[sum(corso==choice&prevReward)/sum(choice>2.5&prevReward&isfinite(corso));...
        sum(corso==choice&ind1)/sum(choice>2.5&ind1&isfinite(corso));...
        sum(corso==choice&ind2)/sum(choice>2.5&ind2&isfinite(corso))];
    pff(:,idx)=[sum(corsf==choice&prevReward)/sum(choice<2.5&prevReward&isfinite(corsf));...
        sum(corsf==choice&ind1)/sum(choice<2.5&ind1&isfinite(corsf));...
        sum(corsf==choice&ind2)/sum(choice<2.5&ind2&isfinite(corsf))];
    %rtf=[rtf,tempf];rto=[rto,tempo];
    if any(pfo(:,idx)>1)||any(pff(:,idx)<0.1)||any(isnan(prevReward))
        keyboard
    end
end

% data2={pfo(2,:)-pfo(1,:),pfo(3,:)-pfo(1,:),...
%     pff(2,:)-pff(1,:),pff(3,:)-pff(1,:)};
% plotlabels.xtl={'Orient. after\newline 1 non-reward','Orient. after\newline 2 non-rewards',...
%     'Freq. after\newline 1 non-reward','Freq. after\newline 2 non-rewards'};

data2={[pfo(2,:)-pfo(1,:),pff(2,:)-pff(1,:)],[pfo(3,:)-pfo(1,:),pff(3,:)-pff(1,:)]};
signrank([pfo(2,:)-pfo(1,:),pff(2,:)-pff(1,:)],[pfo(3,:)-pfo(1,:),pff(3,:)-pff(1,:)])
plotlabels=[];
plotlabels.color={'b'};
plotlabels.xtl={'after 1 \newlinenon-reward','after 2 \newlinenon-rewards'};
plotlabels.xl='';
plotlabels.yl='Performance change';
plotlabels.ttl='Perceptual performance drop with task uncertainty';
hf=plot_bar(data2,plotlabels);
hf.CurrentAxes.YLim(2)=0;% make sure the bars start from 0
Fname='h_perf_cost_bar';
saveas(hf,[Fpath Fname '.svg'],'svg');
savefig(hf,[Fpath Fname '.fig'])
keyboard

plotlabels.xl='reward';% row 1,3
plotlabels.yl='non-reward';% row 2,4
plotlabels.ttl='Perceptual performance';
plotlabels.lgd={'freq task','orient task'};
plot_scatter({pfso,pfsf},plotlabels);

exportgraphics(gcf,[Fpath,'h_scatter_perf_cost.eps'],'BackgroundColor','none','ContentType','vector')

disp(['average perceptual performance ', num2str(nanmean([pfso(:);pfsf(:)]))])
keyboard



%% monkey: [figure S1C] A stim pair with big/small SL/SF changes, what are the likelihood it will trigger a switch: a) on the current trial, b) on the following trial (rewarded/unrewarded), c) on the trial after next
dsl=[];dsf=[];
cho=[];rew=[];
diserr=[];etask=[];
plbig=[];pfbig=[];
% lump all behavioral data together
for idx6=1:length(redfiles)
    redfiles(idx6).name
    load([redfiles(idx6).folder filesep redfiles(idx6).name],'tag*','ts*');
    if numel(tag_choice)<480
        continue;
    end
    getIndices
    absfdiff=abs(sfdiff);absldiff=abs(sldiff);
    if min(absfdiff)==max(absfdiff)
        continue
    end
    
    tempcho=nan(size(tag_choice));
    %     if mean(a7aproj(chosentask==1))>0
    %         tempcho(a7aproj>0)=2;
    %         tempcho(a7aproj<=0)=4;
    %     else
    %         tempcho(a7aproj>0)=4;
    %         tempcho(a7aproj<=0)=2;
    %     end
    etask=[etask,task];
    dsftemp=absfdiff>(min(absfdiff)+max(absfdiff))/2;
    dsf=[dsf,dsftemp];% 1 for big changes; 0 for small changes;
    dsltemp=absldiff>(min(absldiff)+max(absldiff))/2;
    dsl=[dsl,dsltemp];% 1 for big changes; 0 for small changes;
    pfbig=[pfbig,sum(dsftemp)/numel(dsftemp)];
    plbig=[plbig,sum(dsltemp)/numel(dsltemp)];

    cho=[cho,tag_choice];
    %%%if using decoded task
    %cho=[cho,tempcho];
    rew=[rew,rewarded];
    diserr=[diserr,discrimerror];
end
dtask=[0,diff(etask)];% >0 SL->SF; <0 SF->SL
swi=[0,diff(ismember(cho,[1,2]))];% >0 SL->SF; <0 SF->SL
save([Fpath,'allBehavior.mat'],'dsl','dsf','cho','rew','diserr','swi','dtask','etask');



%%% percentage of perceptual and non-perceptual errors triggering switch
ind_se=[];ind_dtask=find(dtask);
ind_corswi=[];
for idxp=1:numel(ind_dtask)
    ind_stt=ind_dtask(idxp);
    ind_end=ind_stt-2+find(swi(ind_stt:end)==dtask(ind_stt),1,'first');
    if ind_stt<=ind_end
        ind_se=[ind_se ind_stt:ind_end];
        ind_corswi=[ind_corswi ind_end];
    end
end
perSwi_p=sum(diserr(ind_corswi))/sum(diserr(ind_se));
perSwi_np=sum(~diserr(ind_corswi))/sum(~diserr(ind_se));
figure;
bar([perSwi_p,perSwi_np]);



figure;
ind_P=find(diserr(1:end-1))+1;
ind_NP=find(~diserr(1:end-1)&~rew(1:end-1))+1;
bar([sum(logical(swi(ind_P)))/numel(ind_P),sum(logical(swi(ind_NP)))/numel(ind_NP)])

ind_P=find(diserr(1:end-1))+1;
sum(logical(swi(ind_P)))/numel(ind_P)
ind_NP=find(~diserr(1:end-1)&~rew(1:end-1))+1;
sum(logical(swi(ind_NP)))/numel(ind_NP)



% reverse correlation is the wrong normalizor
% % SL->SF
% % 0-back
% ind=find(swi>0);
% pBigDsl=sum(dsl(ind))/numel(ind);
% pBigDsf=sum(dsf(ind))/numel(ind);
% % 1-back
% pBigDslR1=sum(dsl(ind-1)&rew(ind-1))/numel(ind);
% pBigDsfR1=sum(dsf(ind-1)&rew(ind-1))/numel(ind);
% pSmallDslR1=sum(~dsl(ind-1)&rew(ind-1))/numel(ind);
% pSmallDsfR1=sum(~dsf(ind-1)&rew(ind-1))/numel(ind);
% pBigDslNR1=sum(dsl(ind-1)&~rew(ind-1))/numel(ind);
% pBigDsfNR1=sum(dsf(ind-1)&~rew(ind-1))/numel(ind);
% pSmallDslNR1=sum(~dsl(ind-1)&~rew(ind-1))/numel(ind);
% pSmallDsfNR1=sum(~dsf(ind-1)&~rew(ind-1))/numel(ind);
% % 2-back
% pBigDslR2=sum(dsl(ind-2)&rew(ind-2)&~swi(ind-1))/sum(~swi(ind-1));
% pBigDsfR2=sum(dsf(ind-2)&rew(ind-2)&~swi(ind-1))/sum(~swi(ind-1));
% pSmallDslR2=sum(~dsl(ind-2)&rew(ind-2)&~swi(ind-1))/sum(~swi(ind-1));
% pSmallDsfR2=sum(~dsf(ind-2)&rew(ind-2)&~swi(ind-1))/sum(~swi(ind-1));
% pBigDslNR2=sum(dsl(ind-2)&~rew(ind-2)&~swi(ind-1))/sum(~swi(ind-1));
% pBigDsfNR2=sum(dsf(ind-2)&~rew(ind-2)&~swi(ind-1))/sum(~swi(ind-1));
% pSmallDslNR2=sum(~dsl(ind-2)&~rew(ind-2)&~swi(ind-1))/sum(~swi(ind-1));
% pSmallDsfNR2=sum(~dsf(ind-2)&~rew(ind-2)&~swi(ind-1))/sum(~swi(ind-1));

% y=[pDslDsf,pDsldsf,pdslDsf,pdsldsf;...
%     pDslDsfR1,pDsldsfR1,pdslDsfR1,pdsldsfR1;...
%     pDslDsfNR1,pDsldsfNR1,pdslDsfNR1,pdsldsfNR1;...
%     pflDslDsfNR1,pflDsldsfNR1,pfldslDsfNR1,pfldsldsfNR1;...
%     pDslDsfR2,pDsldsfR2,pdslDsfR2,pdsldsfR2;...
%     pDslDsfNR2,pDsldsfNR2,pdslDsfNR2,pdsldsfNR2];

y=SR(dsl,dsf,cho,rew,swi);

%%% the new Fig.S1C when split nsplit fold
nsplit=20;
nt_split=floor(numel(dsl)/nsplit);
swlf=[];swfl=[];
for idxc=1:nsplit
    ind=1+(idxc-1)*nt_split:idxc*nt_split;
    [y,bsl]=SR(dsl(ind),dsf(ind),cho(ind),rew(ind),swi(ind));
    swlf(idxc,:)=y(3,:)-nanmean(y(3,:));
    swfl(idxc,:)=y(4,:)-nanmean(y(4,:));
end
hf=figure;
hp=subplot(2,1,1);boxplot(swlf)
xlabel([]);
% xticklabels({'Big \DeltaLoc.\newlineBig \DeltaFreq.','Big \DeltaLoc.\newlineSmall \DeltaFreq.',...
%     'Small \DeltaLoc.\newlineBig \DeltaFreq.','Small \DeltaLoc.\newlineSmall \DeltaFreq.'})
ylabel('Relative switch probability')
title('Loc.->Freq. switch')
hp=subplot(2,1,2);boxplot(swfl)
xlabel([]);
% xticklabels({'Big \DeltaLoc.\newlineBig \DeltaFreq.','Big \DeltaLoc.\newlineSmall \DeltaFreq.',...
%     'Small \DeltaLoc.\newlineBig \DeltaFreq.','Small \DeltaLoc.\newlineSmall \DeltaFreq.'})
ylabel('Relative switch probability')
title('Freq.->Loc. switch')

Fname='m_featureChange_switch_box';
saveas(hf,[Fpath Fname '.pdf'],'pdf');
savefig(hf,[Fpath Fname '.fig'])

keyboard


% plot settings
colmar=0.04;
colgap=0.0;
rowmar=0.02;
rowgap=0.02;
linewidth=1;
fontname='Arial';
fontsize=20.0;
fontcolor=[0 0 0];
markersize=6.0;
set(0,'DefaultFigureWindowStyle','normal');
set(0,'defaultaxesfontname',fontname);
set(0,'defaultaxesfontsize',fontsize);

% the one figure we want now for Fig.S1C
hf=figure;
bar([pDslDsfNR1 pDsldsfNR1 pdslDsfNR1 pdsldsfNR1;pflDslDsfNR1 pflDsldsfNR1 pfldslDsfNR1 pfldsldsfNR1]',1);
xlabel([]);
xticklabels({'Big \DeltaLoc.\newlineBig \DeltaFreq.','Big \DeltaLoc.\newlineSmall \DeltaFreq.',...
    'Small \DeltaLoc.\newlineBig \DeltaFreq.','Small \DeltaLoc.\newlineSmall \DeltaFreq.'})
ylabel('Probability of switch on next')
title('Monkeys switch more after unrewarded trial with large feature changes')
legend({'Loc.->Freq. switch','Freq.->Loc. switch'})
Fname='m_featureChange_switch_bar';
saveas(hf,[Fpath Fname '.pdf'],'pdf');
savefig(hf,[Fpath Fname '.fig'])
%axis([rangex,rangey]);


% the bigger 3*1 plot
%figure properties
fh2=figure;
H2=[subplot(3,1,1) subplot(3,1,2) subplot(3,1,3)];
set(H2, 'DefaultTextFontName', fontname);
set(H2, 'DefaultTextFontSize', fontsize);
fPosition=[1 1 8.5 13];
set(fh2, 'Units', 'centimeters', 'Position',  fPosition);

% panel A
%object
if isempty(axescheck(H2(1)))
    disp('Warning: invalid axes');
    keyboard;
else
    %Semilog plot: h411=semilogx(H4(1),0:1:maxlag,[1e-6 acc1(1,:)./acc1(2,:)],'r');hold(H4(1),'on');
    %Box plot: h411=boxplot(H4(1),[ai_fr fai_fr]', [zeros(1,length(ai_fr)) ones(1,length(fai_fr))]','notch',1,'labels',[{'Spatial'} {'Feature'}]);
    h211=bar(H2(1),[pDslDsf pDsldsf pdslDsf pdsldsf; 0 0 0 0]);
end
% %properties object
h211(1).DisplayName='big SL; big SF';
h211(2).DisplayName='big SL; small SF';
h211(3).DisplayName='small SL; big SF';
h211(4).DisplayName='small SL; small SF';
% set(h211,'LineWidth',linewidth);%set(h211,'Marker','o');
% set(h212,'LineWidth',linewidth);%set(h212,'Marker','square');
% %auxiliaries and texts
% plot(H2(1),[0,0],[yrange],'k','LineWidth',linewidth);%dashed horizontal line: plot(H2(1),xlim(H2(1)),[0,0],'--','Color',[0.6,0.6,0.6]);
% plot(H2(1),[200,200],[yrange],'k','LineWidth',linewidth);
% H2pan(1)=axes('Position',[0 2/3 1 1/3],'Visible','off');
% h210=text(0,0.9,'A');
% %properties auxiliaries and texts
% set(h210,'FontName',fontname);set(h210,'FontSize',fontsize*1.5);
% set(h210,'Color','k');set(h210,'FontWeight','bold');
%legend
%h214=legend([h211,h212],'V1','7a','Location','East');
h214=legend('Location','East');
%properties legend
set(h214,'Box','off');
%v212=get(h214,'Position');set(h214,'Position',[v212(1)+0.05 v212(2) v212(3:4)]);
set(h214,'FontName',fontname);set(h214,'FontSize',fontsize);h214.TextColor=[0 0 0];
legend(H2(1),'boxoff');set(h214,'Color','none');
% %panel properties
% set(H2(1),'YTick',0.5:0.1:0.7);%axis(H2(1),[]);
% v211=get(H2(1),'OuterPosition');DeboxGraph(H2(1));
% H2(1).FontName=fontname;H2(1).FontSize=fontsize;
set(H2(1),'XTick',[]);%set(H2(1),'XTickLabel',{'1' '4' '10' '100'});
% H2(1).XColor=fontcolor;H2(1).YColor=fontcolor;
% %set(H2(1),'YTick',-1:max(acc0(1:maxlag))+1);%set(H2(1),'YTickLabel',{'-1' '0' '1'});
% h216=xlabel(H2(1),'Time relative to Stim1 onset (ms)');set(h216,'FontName',fontname);set(h216,'FontSize',fontsize);h216.Color=fontcolor;
% h217=ylabel(H2(1),' ');set(h217,'FontName',fontname);set(h217,'FontSize',fontsize);h217.Color=fontcolor;
% set(H2(1),'OuterPosition',[colmar (2-rowmar+rowgap*2)/3 1-colmar*2 (1-rowmar*2-rowgap*2)/3]);
% axis(H2(1),[-50 400 yrange]);
% %save source data
% %sdA=[1:1:maxlag;acc1(1:maxlag);acc0(1:maxlag);acc0n(1:maxlag)];
% %dlmwrite('fig2vbAsd.txt',sdA);

% panel B
%object
if isempty(axescheck(H2(2)))
    disp('Warning: invalid axes');
    keyboard;
else
    %Semilog plot: h411=semilogx(H4(1),0:1:maxlag,[1e-6 acc1(1,:)./acc1(2,:)],'r');hold(H4(1),'on');
    %Box plot: h411=boxplot(H4(1),[ai_fr fai_fr]', [zeros(1,length(ai_fr)) ones(1,length(fai_fr))]','notch',1,'labels',[{'Spatial'} {'Feature'}]);
    h221=bar(H2(2),[pDslDsfR1 pDsldsfR1 pdslDsfR1 pdsldsfR1; ...
        pDslDsfNR1 pDsldsfNR1 pdslDsfNR1 pdsldsfNR1]);
end
% %properties object
% set(h221,'LineWidth',linewidth);%set(h221,'Marker','o');
% set(h222,'LineWidth',linewidth);%set(h222,'Marker','square');
% %auxiliaries and texts
% plot(H2(2),[0,0],[yrange],'k','LineWidth',linewidth);%dashed horizontal line: plot(H2(2),xlim(H2(2)),[0,0],'--','Color',[0.6,0.6,0.6]);
% plot(H2(2),[200,200],[yrange],'k','LineWidth',linewidth);
% H2pan(2)=axes('Position',[0 1/3 1 1/3],'Visible','off');
% h220=text(0,0.9,'B');
% %properties auxiliaries and texts
% set(h220,'FontName',fontname);set(h220,'FontSize',fontsize*1.5);
% set(h220,'Color','k');set(h220,'FontWeight','bold');
% %legend
% h224=legend([h221,h222],'V1','7a','Location','North');
% %properties legend
% set(h224,'Box','off');
% v222=get(h224,'Position');set(h224,'Position',[v222(1)+0.05 v222(2) v222(3:4)]);
% set(h224,'FontName',fontname);set(h224,'FontSize',fontsize);h224.TextColor=[0 0 0];
% legend(H2(2),'boxoff');set(h224,'Color','none');
% %panel properties
% set(H2(2),'YTick',0.5:0.1:0.7);%axis(H2(2),[]);
% v221=get(H2(2),'OuterPosition');DeboxGraph(H2(2));
H2(2).FontName=fontname;H2(2).FontSize=fontsize;
set(H2(2),'XTick',[1 2]);set(H2(2),'XTickLabel',{'reward','no reward'});
H2(2).XColor=fontcolor;H2(2).YColor=fontcolor;
h226=xlabel(H2(2),'One trial back');set(h226,'FontName',fontname);set(h226,'FontSize',fontsize);h226.Color=fontcolor;
%h227=ylabel(H2(2),{'Normalized'; 'autocorrelation'});set(h227,'FontName',fontname);set(h227,'FontSize',fontsize);h227.Color=fontcolor;
h227=ylabel(H2(2),'Percentage of switch');set(h227,'FontName',fontname);set(h227,'FontSize',fontsize);h227.Color=fontcolor;
set(H2(2),'OuterPosition',[colmar (1+rowmar+rowgap)/3 1-colmar*2 (1-rowmar*2-rowgap*2)/3]);
%axis(H2(2),[-150 300 yrange]);
% %save source data
% %sdA=[1:1:maxlag;acc1(1:maxlag);acc0(1:maxlag);acc0n(1:maxlag)];

% panel C
%object
if isempty(axescheck(H2(3)))
    disp('Warning: invalid axes');
    keyboard;
else
    %Semilog plot: h411=semilogx(H4(1),0:1:maxlag,[1e-6 acc1(1,:)./acc1(2,:)],'r');hold(H4(1),'on');
    %Box plot: h411=boxplot(H4(1),[ai_fr fai_fr]', [zeros(1,length(ai_fr)) ones(1,length(fai_fr))]','notch',1,'labels',[{'Spatial'} {'Feature'}]);
    h231=bar(H2(3),[pDslDsfR2 pDsldsfR2 pdslDsfR2 pdsldsfR2; ...
        pDslDsfNR2 pDsldsfNR2 pdslDsfNR2 pdsldsfNR2]);
end
% %properties object
% set(h231,'LineWidth',linewidth);%set(h231,'Marker','o');
% set(h232,'LineWidth',linewidth);%set(h232,'Marker','square');
% % %legend
% % h234=legend(H2(3),'V1','7a','Location','Northeast');
% % %properties legend
% % set(h234,'Box','off');
% % v232=get(h234,'Position');set(h234,'Position',[v232(1)+0.05 v232(2) v232(3:4)]);
% % set(h234,'FontName',fontname);set(h234,'FontSize',fontsize);h234.TextColor=[0 0 0];
% % legend(H2(3),'boxoff');set(h234,'Color','none');
% %auxiliaries and texts
% plot(H2(3),[0,0],[yrange],'k','LineWidth',linewidth);%dashed horizontal line: plot(H2(3),xlim(H2(3)),[0,0],'--','Color',[0.6,0.6,0.6]);
% plot(H2(3),[-250,-250],[yrange],'k','LineWidth',linewidth);
% H2pan(3)=axes('Position',[0 0 1 1/3],'Visible','off');
% h230=text(0,0.9,'C');
% %properties auxiliaries and texts
% set(h230,'FontName',fontname);set(h230,'FontSize',fontsize*1.5);
% set(h230,'Color','k');set(h230,'FontWeight','bold');
% %panel properties
v231=get(H2(3),'OuterPosition');DeboxGraph(H2(3));
H2(3).FontName=fontname;H2(3).FontSize=fontsize;
set(H2(3),'XTick',[-200 0 200]);%set(H2(3),'XTickLabel',{'1' '4' '10' '100'});
H2(3).XColor=fontcolor;H2(3).YColor=fontcolor;
set(H2(3),'YTick',0.5:0.1:0.7);%set(H2(3),'YTick',-1:max(acc0(1:maxlag))+1);%set(H2(3),'YTickLabel',{'-1' '0' '1'});
h236=xlabel(H2(3),'Two trials back');set(h236,'FontName',fontname);set(h236,'FontSize',fontsize);h236.Color=fontcolor;
h237=ylabel(H2(3),' ');set(h237,'FontName',fontname);set(h237,'FontSize',fontsize);h237.Color=fontcolor;
set(H2(3),'OuterPosition',[colmar rowmar 1-colmar*2 (1-rowmar*2-rowgap*2)/3]);
%axis(H2(3),[-250 200 yrange]);
% %save source data
% %sdA=[1:1:maxlag;acc1(1:maxlag);acc0(1:maxlag);acc0n(1:maxlag)];
% %dlmwrite('fig2vbAsd.txt',sdA);
% %dlmwrite('fig2vbAsd.txt',sdA);
% %save
% saveas(fh2,[UseCurrentDirectory 'reward_' aurocFiles(idx).name(1:end-4) '.fig'],'fig');
disp('dww')
keyboard

%% monkey: [figure 5] Microstimulation V1, R nR effect
perf_B=[];p_sw=[];md7ap=[];
pChoice=[];
for idx6=1:length(redfiles_v1us)
    %sesname=redfiles_v1us(idx6).name
    i1=strfind(redfiles_v1us(idx6).name,'Stim');
    i2=strfind(redfiles_v1us(idx6).name,'_0');
    uschn=str2num(redfiles_v1us(idx6).name(i1+4:i2-1));
    load([redfiles_v1us(idx6).folder filesep redfiles_v1us(idx6).name]);
    getIndices;
    switchNext=circshift(iSwitch,-1);
    a7a1=nan(size(allSpk7a));
    V10=nan(size(allSpkV1));
    V11=nan(size(allSpkV1));
    V12=nan(size(allSpkV1));
    a7aproj=nan(size(allSpk7a,2),1);
    V1proj_sl=nan(size(allSpkV1,2),1);
    V1proj_sf=nan(size(allSpkV1,2),1);
    for idx7=1:size(allSpk7a,2)
        a7a1(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)+latency7a&x<ts_events(5,idx7)+latency7a),allSpk7a(:,idx7));%during gap
        V10(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)-0.2&x<ts_events(4,idx7)),allSpkV1(:,idx7));%before 1st stim
        V11(:,idx7)=cellfun(@(x) sum(x>ts_events(4,idx7)+latencyV1&x<ts_events(5,idx7)+latencyV1),allSpkV1(:,idx7));%during 1st stim
        if isnan(ts_events(11,idx7))
            V12(:,idx7)=cellfun(@(x) sum(x>ts_events(6,idx7)+latencyV1&x<ts_events(7,idx7)+latencyV1),allSpkV1(:,idx7));%during 2nd stim
        end
    end
    %%% delete nonresponsive V1
    %     ind_del=mean(V11,2)<1.25*mean(V10,2)|mean(V11,2)<1;%PNAS 2020 criteria
    %     tempV11=V11;V11(ind_del,:)=[];
    %     tempV12=V12;V12(ind_del,:)=[];
    %     nV1=size(V11,1);
    %%% normalize V1
    zV1=zscore([V11 V12]');
    zV11=zV1(1:size(allSpkV1,2),:);
    zV12=zV1(size(allSpkV1,2)+1:end,:);
    V1diff=zV12';
    %%% find 7a belief strength
    x=zscore(a7a1');
    tag=chosentask;
    ind_del=isnan(sum(x,2));
    x(ind_del,:)=[];tag(ind_del)=[];
    try
        [c,err,post,logl,str]=classify(x,x,tag);
        a7aperf=1-err;
        a7aproj= (str(1,2).const + x*str(1,2).linear)';
        d7ap=[diff(a7aproj),nan];
    end

    [Conditions,~,Condition_IDX] = unique([sl1; sl2]','rows');%XC

    sfvals=unique(sf2);
    frs=nan(size(sfvals));
    for idxK=1:numel(sfvals)
        frs(idxK)=nanmean(V12(uschn,sf2==sfvals(idxK)));
    end
    [~,imax]=max(frs);
    cup=Conditions(:,1)<sfvals(imax);
    cdn=Conditions(:,1)>sfvals(imax);
    cright=1:4;cleft=5:8;
    numcond=length(unique(Condition_IDX));

    %     if sum(sldiff<0&tag_choice==1)+sum(sldiff>0&tag_choice==2)<...
    %             sum(sldiff>0&tag_choice==1)+sum(sldiff<0&tag_choice==2)
    %         slRsfI=true
    %     else
    %         slRsfI=false
    %     end

    for idx=1:numcond
        ind_con=Condition_IDX'==idx&isnan(ts_events(11,:))&chosentask==2;% control chosen sl
        ind_eus=Condition_IDX'==idx&~isnan(ts_events(11,:))&chosentask==2;% microstimulation chosen sl
        if ~any(ind_con&~rewarded)||~any(ind_eus&~rewarded)
            continue
        end

        %         if idx<4.5
        %             temp1=[sum(tag_choice(ind_con)==1)/sum(ind_con);...
        %                 sum(tag_choice(ind_eus)==1)/sum(ind_eus)];
        %         else
        %             temp1=[sum(tag_choice(ind_con)==2)/sum(ind_con);...
        %                 sum(tag_choice(ind_eus)==2)/sum(ind_eus)];
        %         end

        %if xor(Conditions(idx,1)<0,slRsfI)
        if Conditions(idx,1)<0
            temp1=[sum(tag_choice==1&prevReward&ind_con)/sum(ind_con&prevReward);...
                sum(tag_choice==1&prevReward&ind_eus)/sum(ind_eus&prevReward);...
                sum(tag_choice==1&~prevReward&ind_con)/sum(ind_con&~prevReward);...
                sum(tag_choice==1&~prevReward&ind_eus)/sum(ind_eus&~prevReward)];
            %disp('favors sf+')
        else
            temp1=[sum(tag_choice==2&prevReward&ind_con)/sum(ind_con&prevReward);...
                sum(tag_choice==2&prevReward&ind_eus)/sum(ind_eus&prevReward);...
                sum(tag_choice==2&~prevReward&ind_con)/sum(ind_con&~prevReward);...
                sum(tag_choice==2&~prevReward&ind_eus)/sum(ind_eus&~prevReward)];
            %disp('favors sf-')
        end
        if temp1(4)-temp1(3)<0&&temp1(4)-temp1(3)>-0.031
            %-temp1(4)+temp1(3)>0.2
            sesname=redfiles_v1us(idx6).name
            Conditions(idx,1)
            keyboard
        end
        pChoice=[pChoice,temp1];
    end
    Conditions;
end

% plotlabels.xl='Control';% row 1,3
% plotlabels.yl='Microstimulation';% row 2,4
% plotlabels.ttl='Perceptual performance';
% plot_scatter({perf_B},plotlabels);
% plotlabels.ttl='Switch rate';
% plot_scatter({p_sw},plotlabels);
% plotlabels.ttl='7a change';
% plot_scatter({md7ap},plotlabels);
plotlabels.ttl='miscrostim effects';
plotlabels.xl='High task certainty';% row 1,3
plotlabels.yl='Low task certainty';% row 2,4
plotlabels.ttl='Proportion of microstimulated choice';
plotlabels.xl='Control';% row 1,3
plotlabels.yl='Microstimulation';% row 2,4
plotlabels.lgd={'High task certainty','Low task certainty'};
plot_scatter({[pChoice(1,:);pChoice(2,:)],[pChoice(3,:);pChoice(4,:)]},plotlabels);
hold on;
for idx=1:size(pChoice,2)
    hq=quiver(pChoice(1,idx)',pChoice(2,idx)',pChoice(3,idx)'-pChoice(1,idx)',pChoice(4,idx)'-pChoice(2,idx)',0);
    if pChoice(3,idx)-pChoice(1,idx)-pChoice(4,idx)+pChoice(2,idx)<0
        hq.Color=0.3*ones(1,3);
    else
        hq.Color=0.7*ones(1,3);
    end
end
savefig(gcf,[Fpath,'mstimRNR.fig'])
exportgraphics(gcf,[Fpath 'mstimRNR.eps'],'BackgroundColor','none','ContentType','vector')
plot_scatter({[pChoice(2,:)-pChoice(1,:);pChoice(4,:)-pChoice(3,:)]},plotlabels);

plotlabels.cutoff=0;
plotlabels.xl='High vs. Low task certainty';
plotlabels.yl='Proportion of Conditions';
plotlabels.ttl='Miscrostim effects difference';
plotlabels.color={[0.5,0.5,0.5]};
plotlabels.array=-0.7:0.1:0.7;
%plotlabels.style=1;
plotlabels.norm=1;
%plotlabels.lgd={'Location task','Frequency task'};
[nh,hf]=plot_hist({pChoice(3,:)-pChoice(1,:)-pChoice(4,:)+pChoice(2,:)},plotlabels);
savefig(gcf,[Fpath,'mstimRNR_hist.fig'])
exportgraphics(gcf,[Fpath 'mstimRNR_hist.eps'],'BackgroundColor','none','ContentType','vector')
keyboard

%% ================

%% some functions
function y=nmean(x)
if isempty(nanmean(x))
    y=nan;
else
    y=nanmean(x);
end
end

%%% calculate switch rate
function [y,bsl]=SR(dsl,dsf,cho,rew,swi)
    % SL->SF
    ind=swi>0;crule=[3,4];
    
    % 0-back: first panel: likelihood of switching on the current trial for big/small L/F on the current trial
    % ind: trials where monkey switched rule
    % dsl / dsf: trials where changes were big
    % ismember(circshift(cho,1),crule): whether monkey was doing location task on the last trial
    ind0=dsl&dsf&ismember(circshift(cho,1),crule);
    pDslDsf=sum(ind0&ind)/sum(ind0);
    ind0=dsl&~dsf&ismember(circshift(cho,1),crule);
    pDsldsf=sum(ind0&ind)/sum(ind0);
    ind0=~dsl&dsf&ismember(circshift(cho,1),crule);
    pdslDsf=sum(ind0&ind)/sum(ind0);
    ind0=~dsl&~dsf&ismember(circshift(cho,1),crule);
    pdsldsf=sum(ind0&ind)/sum(ind0);
    
    % 1-back: second panel: likelihood of switching on the current trial for big/small L/F and reward/nonreward on the last trial
    ind0=circshift(dsl,1)&circshift(dsf,1)&circshift(rew,1)&ismember(circshift(cho,1),crule);
    pDslDsfR1=sum(ind0&ind)/sum(ind0);
    ind0=circshift(dsl,1)&circshift(dsf,1)&~circshift(rew,1)&ismember(circshift(cho,1),crule);
    pDslDsfNR1=sum(ind0&ind)/sum(ind0);
    ind0=circshift(dsl,1)&~circshift(dsf,1)&circshift(rew,1)&ismember(circshift(cho,1),crule);
    pDsldsfR1=sum(ind0&ind)/sum(ind0);
    ind0=circshift(dsl,1)&~circshift(dsf,1)&~circshift(rew,1)&ismember(circshift(cho,1),crule);
    pDsldsfNR1=sum(ind0&ind)/sum(ind0);
    
    ind0=~circshift(dsl,1)&circshift(dsf,1)&circshift(rew,1)&ismember(circshift(cho,1),crule);
    pdslDsfR1=sum(ind0&ind)/sum(ind0);
    ind0=~circshift(dsl,1)&circshift(dsf,1)&~circshift(rew,1)&ismember(circshift(cho,1),crule);
    pdslDsfNR1=sum(ind0&ind)/sum(ind0);
    ind0=~circshift(dsl,1)&~circshift(dsf,1)&circshift(rew,1)&ismember(circshift(cho,1),crule);
    pdsldsfR1=sum(ind0&ind)/sum(ind0);
    ind0=~circshift(dsl,1)&~circshift(dsf,1)&~circshift(rew,1)&ismember(circshift(cho,1),crule);
    pdsldsfNR1=sum(ind0&ind)/sum(ind0);
    

    
    % 2-back: third panel: likelihood of switching on the current trial for big/small L/F and reward/nonreward 2 trials back
    ind0=circshift(dsl,2)&circshift(dsf,2)&circshift(rew,2)&ismember(circshift(cho,2),crule);
    pDslDsfR2=sum(ind0&ind)/sum(ind0);
    ind0=circshift(dsl,2)&circshift(dsf,2)&~circshift(rew,2)&ismember(circshift(cho,2),crule);
    pDslDsfNR2=sum(ind0&ind)/sum(ind0);
    ind0=circshift(dsl,2)&~circshift(dsf,2)&circshift(rew,2)&ismember(circshift(cho,2),crule);
    pDsldsfR2=sum(ind0&ind)/sum(ind0);
    ind0=circshift(dsl,2)&~circshift(dsf,2)&~circshift(rew,2)&ismember(circshift(cho,2),crule);
    pDsldsfNR2=sum(ind0&ind)/sum(ind0);
    
    ind0=~circshift(dsl,2)&circshift(dsf,2)&circshift(rew,2)&ismember(circshift(cho,2),crule);
    pdslDsfR2=sum(ind0&ind)/sum(ind0);
    ind0=~circshift(dsl,2)&circshift(dsf,2)&~circshift(rew,2)&ismember(circshift(cho,2),crule);
    pdslDsfNR2=sum(ind0&ind)/sum(ind0);
    ind0=~circshift(dsl,2)&~circshift(dsf,2)&circshift(rew,2)&ismember(circshift(cho,2),crule);
    pdsldsfR2=sum(ind0&ind)/sum(ind0);
    ind0=~circshift(dsl,2)&~circshift(dsf,2)&~circshift(rew,2)&ismember(circshift(cho,2),crule);
    pdsldsfNR2=sum(ind0&ind)/sum(ind0);

    % 1-back extra:sf->sl, 1nr
    ind=swi<0;
    ind0=circshift(dsl,1)&circshift(dsf,1)&~circshift(rew,1)&~ismember(circshift(cho,1),crule);
    pflDslDsfNR1=sum(ind0&swi<0)/sum(ind0);
    ind0=circshift(dsl,1)&~circshift(dsf,1)&~circshift(rew,1)&~ismember(circshift(cho,1),crule);
    pflDsldsfNR1=sum(ind0&swi<0)/sum(ind0);
    ind0=~circshift(dsl,1)&circshift(dsf,1)&~circshift(rew,1)&~ismember(circshift(cho,1),crule);
    pfldslDsfNR1=sum(ind0&swi<0)/sum(ind0);
    ind0=~circshift(dsl,1)&~circshift(dsf,1)&~circshift(rew,1)&~ismember(circshift(cho,1),crule);
    pfldsldsfNR1=sum(ind0&swi<0)/sum(ind0);

    y=[pDslDsf,pDsldsf,pdslDsf,pdsldsf;...
        pDslDsfR1,pDsldsfR1,pdslDsfR1,pdsldsfR1;...
        pDslDsfNR1,pDsldsfNR1,pdslDsfNR1,pdsldsfNR1;...
        pflDslDsfNR1,pflDsldsfNR1,pfldslDsfNR1,pfldsldsfNR1;...
        pDslDsfR2,pDsldsfR2,pdslDsfR2,pdsldsfR2;...
        pDslDsfNR2,pDsldsfNR2,pdslDsfNR2,pdsldsfNR2];

    bsl=[sum(swi>0)/sum(ismember(cho,crule)),sum(swi<0)/sum(~ismember(cho,crule))];
end


