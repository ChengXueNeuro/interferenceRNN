function [perf,pred]=looreg(x,tag,typ)
% takes in data (x observation * variables) and their respective label
% (tag), leave out n/2 for each label (n is the lesser number of the two
% labels). returns the average auroc on the svm found axis for Nperm random
% permutations

nt=numel(tag);
pred = nan(size(tag));
for nn=1:nt % leave one out
    train_ids = setdiff(1:nt,nn);
    %%% get weights
    b=regress(tag(train_ids),[x(train_ids,:),ones(nt-1,1)]);
    %%% get predictions
    pred(nn,1)=[x(nn,:),1]*b;
end
if strcmp(typ,'Kendall')
    temp1=corr([pred,tag],'Type','Kendall','rows','complete'); 
elseif strcmp(typ,'Pearson')
    temp1=corr([pred,tag]);
end
perf=temp1(1,2);