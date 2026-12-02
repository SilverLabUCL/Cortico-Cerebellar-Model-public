function out=merge_structs(data1,data2)

%% check data1 and data2 compatibility
tmp1=data1.parameters;
tmp2=data2.parameters;
tmp1.RNseed=[];
tmp1.RNseed_target=[];
tmp1.Nreal=[];
tmp1.Nreal_indv=[];
tmp2.RNseed=[];
tmp2.RNseed_target=[];
tmp2.Nreal=[];
tmp2.Nreal_indv=[];
if(isequaln(tmp1,tmp2))
else
    error('Data structures incompatible.');
end

Nreal1=data1.parameters.Nreal;
Nreal2=data2.parameters.Nreal;

%% parameters
for i=1:data1.parameters.Npara
    
    if(isfield(data1,'frequencies'))
        temp1.frequencies(i).para=data1.frequencies(i,:);
        temp1.amplitudes(i).para=data1.amplitudes(i,:);
        temp1.phases(i).para=data1.phases(i,:);
    end
    if(isfield(data1,'frequencies_intf'))
        temp1.frequencies_intf(i).para=data1.frequencies_intf(i,:);
        temp1.amplitudes_intf(i).para=data1.amplitudes_intf(i,:);
        temp1.phases_intf(i).para=data1.phases_intf(i,:);
    end
end

for i=1:data1.parameters.Npara
    
    if(isfield(data2,'frequencies'))
        temp2.frequencies(i).para=data2.frequencies(i,:);
        temp2.amplitudes(i).para=data2.amplitudes(i,:);
        temp2.phases(i).para=data2.phases(i,:);
    end
    if(isfield(data2,'frequencies_intf'))
        temp2.frequencies_intf(i).para=data2.frequencies_intf(i,:);
        temp2.amplitudes_intf(i).para=data2.amplitudes_intf(i,:);
        temp2.phases_intf(i).para=data2.phases_intf(i,:);
    end
end

%% create output structure
out= structfun(@(x) [], data1, 'UniformOutput', false);
out.parameters=data2.parameters;
out.parameters.RNseed=[data1.parameters.RNseed; data2.parameters.RNseed];
out.parameters.Nreal=Nreal1+Nreal2;
if(isfield(data1.parameters,'Nreal_indv'))
    out.parameters.Nreal_indv=[data1.parameters.Nreal_indv, Nreal2];
else
    out.parameters.Nreal_indv=[Nreal1, Nreal2];
end
out.simcount=[data1.simcount; data2.simcount];

fn = fieldnames(out);
ind=ismember(fn, {'parameters';'simcount';'time_test';'target_test';'frequencies';'amplitudes';'phases';'frequencies_intf';'amplitudes_intf';'phases_intf'});
fn(ind)=[];

for k=1:length(fn)
    tmp=[];
    for i=1:data1.parameters.Npara
        sd=size(data1.(fn{k}){i});
        pidx=find(sd==Nreal1);
        if(strcmp(fn{k},'R_cereb') || strcmp(fn{k},'Angles_cereb') || strcmp(fn{k},'Angles_ctx'))
            tmp{i,1}=cat(3, data1.(fn{k}){i}, data2.(fn{k}){i}); %#ok<AGROW>
        elseif(isempty(pidx) || length(pidx)>1)
            tmp{i,1}=[data1.(fn{k}){i}; data2.(fn{k}){i}]; %#ok<AGROW>
        else
            tmp{i,1}=cat(pidx, data1.(fn{k}){i}, data2.(fn{k}){i}); %#ok<AGROW>
        end
    end
    out.(fn{k})=tmp;
end

out.time_test=data1.time_test;

for i=1:data1.parameters.Npara
    out.target_test{i}=[data1.target_test{i} data2.target_test{i}];
end

% remove redundant target signals
for i=1:data1.parameters.Npara 
    out.target_test{i}(:,2:end)=[]; 
end

if(isfield(data1,'frequencies'))
    out.frequencies=[];
    out.amplitudes=[];
    out.phases=[];
    for i=1:data1.parameters.Npara
        out.frequencies=[out.frequencies; temp1.frequencies(i).para];
        out.amplitudes=[out.amplitudes; temp1.amplitudes(i).para];
        out.phases=[out.phases; temp1.phases(i).para];
    end
end

if(isfield(data1,'frequencies_intf'))
    out.frequencies_intf=[];
    out.amplitudes_intf=[];
    out.phases_intf=[];
    for i=1:data1.parameters.Npara
        out.frequencies_intf=[out.frequencies_intf; temp1.frequencies_intf(i).para];
        out.amplitudes_intf=[out.amplitudes_intf; temp1.amplitudes_intf(i).para];
        out.phases_intf=[out.phases_intf; temp1.phases_intf(i).para];
    end
end

end