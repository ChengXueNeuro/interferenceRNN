function[pcor,predicted,bad]=lopoclassify(data,group)

%data is numtrialsxnumneur, group is numtrialsx1
predicted=nan;pcor=nan;bad=nan;
s=sum(data,2);
bad=~isfinite(s);
data(bad,:)=[];group(bad)=[];
numtrials=size(data,1);
G=unique(group);
if numel(G)~=2
    disp(['number of groups should be 2 (' num2str(numel(G)) ' detected)'])
    return
end
ind2=find(group==G(2));
ind1=find(group==G(1));
pairs=combvec0(ind1,ind2);
if size(pairs,1)~=2
    pairs=combvec0(ind1',ind2');
end
predicted=nan(1,numel(pairs));% 0 for false

for i=1:size(pairs,2)    
    this=setdiff(1:numtrials,pairs(:,i));
    temp=classify(data(pairs(:,i),:),data(this,:).*(1+1e-6*(rand(size(data(this,:)))-0.5)),group(this));
    if size(temp,1)>1
        temp=temp';
    end
    tempair=group(pairs(:,i));
    predicted(2*i-1:2*i)=temp==tempair(:)';
end

pcor=sum(predicted)/numel(predicted);
% if pcor<.5,
%     pcor=1-pcor;
% end