function [perf,perfs]=classify_balanced(x,tag,Nperm)
% takes in data (x observation * variables) and their respective label
% (tag), leave out n/2 for each label (n is the lesser number of the two
% labels). returns the average auroc on the svm found axis for Nperm random
% permutations
labels=unique(tag);
if numel(labels)-2
    disp('has to be two labels')
    perf=nan;
    return
end
% delete NaN
ind_del=isnan(sum(x,2));
x(ind_del,:)=[];tag(ind_del)=[];
nl1=sum(tag==labels(1));
nl2=sum(tag==labels(2));

if nl1*nl2<=Nperm||min(nl1,nl2)<=size(x,2)
    perf=lopoclassify(x,tag);
else
    perfs=nan(1,Nperm);
    n=floor(min([sum(tag==labels(1)),sum(tag==labels(2))])/2);
    % if n<size(x,2)
    %     perf=nan;
    %     return
    % end
    for idx=1:Nperm
        ind1=randsample(find(tag==labels(1)),sum(tag==labels(1)));
        ind2=randsample(find(tag==labels(2)),sum(tag==labels(2)));
        data_train=[x(ind1(1:end-n),:);x(ind2(1:end-n),:)];
        tag_train=[labels(1)*ones(numel(ind1)-n,1);labels(2)*ones(numel(ind2)-n,1)];
        data_test=[x(ind1(end-n+1:end),:);x(ind2(end-n+1:end),:)];
        tag_test=[labels(1)*ones(n,1);labels(2)*ones(n,1)];
        %try
            tag_pred=classify(data_test,data_train.*(1+1e-6*(rand(size(data_train))-0.5)),tag_train);
            perfs(idx)=sum(tag_test==tag_pred)/n/2;
        %end
    end
    perf=nanmedian(perfs);
end
