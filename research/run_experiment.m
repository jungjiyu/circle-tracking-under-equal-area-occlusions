function summary = run_experiment()
% Reproduce all 128 tracking runs in base MATLAB. No toolboxes required.
% Input images are 3-label rasters (background=0, target=1, screen=2).
root = fileparts(mfilename('fullpath'));
d = load(fullfile(root,'data','inputs.mat'));
outdir = fullfile(root,'matlab_results');
if ~isfolder(outdir), mkdir(outdir); end
methods = ["centroid","predict","area_gate","arc","geometry_gate"];
shapes = ["side","strip"];
nMethods = numel(methods);
nSeq = size(d.labels,4);
T = size(d.labels,3);
idx = double(d.occluded_frames(:));
nFractions = numel(d.fractions);
N = nSeq*nMethods;
trialID = zeros(N,1); fraction = zeros(N,1); shape = strings(N,1);
method = strings(N,1); rmse = zeros(N,1); updateRate = zeros(N,1);
estimates = zeros(T,2,nMethods,nSeq);
updates = false(T,nMethods,nSeq);
row = 0;
for seq=1:nSeq
    trial = floor((seq-1)/(2*nFractions))+1;
    fi = mod(floor((seq-1)/2),nFractions)+1;
    si = mod(seq-1,2)+1;
    truth = squeeze(d.truth(trial,:,:));
    [tracks,used] = track_sequence(d.labels(:,:,:,seq));
    estimates(:,:,:,seq) = tracks;
    updates(:,:,seq) = used;
    for m=1:nMethods
        row = row+1;
        trialID(row)=trial; fraction(row)=d.fractions(fi); shape(row)=shapes(si);
        method(row)=methods(m);
        err = tracks(idx,:,m)-truth(idx,:);
        rmse(row)=sqrt(mean(sum(err.^2,2)));
        updateRate(row)=mean(used(idx,m));
    end
end
summary=table(trialID,fraction,shape,method,rmse,updateRate, ...
    'VariableNames',{'trial','fraction','shape','method','rmse_px','update_rate'});
writetable(summary,fullfile(outdir,'trial_results.csv'));
save(fullfile(outdir,'frame_results.mat'),'estimates','updates','methods');
ref=readtable(fullfile(root,'results','trial_results.csv'),'TextType','string');
assert(isequal(summary.trial,ref.trial) && isequal(summary.fraction,ref.fraction) ...
    && isequal(summary.method,ref.method) && isequal(summary.shape,ref.shape), ...
    'Reference row order differs.');
assert(max(abs(rmse-ref.rmse_px)) < 1e-5 && ...
    max(abs(updateRate-ref.update_rate)) < 1e-8, ...
    'Trial metrics differ from the independent reference. Inspect matlab_results.');
framesRef=readtable(fullfile(root,'results','frame_results.csv'),'TextType','string');
assert(isequal(framesRef.sequence,repelem((1:nSeq)',T*nMethods)) && ...
    isequal(framesRef.frame,repmat((1:T)',nMethods*nSeq,1)) && ...
    isequal(framesRef.method,repmat(repelem(methods(:),T),nSeq,1)), ...
    'Reference sequence, frame or method order differs.');
referenceX=reshape(framesRef.estimate_x,[T,nMethods,nSeq]);
referenceY=reshape(framesRef.estimate_y,[T,nMethods,nSeq]);
referenceUsed=reshape(logical(framesRef.updated),[T,nMethods,nSeq]);
estimateX=reshape(estimates(:,1,:,:),[T,nMethods,nSeq]);
estimateY=reshape(estimates(:,2,:,:),[T,nMethods,nSeq]);
assert(max(abs(estimateX(:)-referenceX(:)))<1e-5 ...
    && max(abs(estimateY(:)-referenceY(:)))<1e-5 ...
    && isequal(updates,referenceUsed), 'Per-frame outputs differ from the reference.');
fig=figure('Color','white','Name','Occlusion geometry');
for si=1:2
    subplot(1,2,si); hold on
    for m=1:nMethods
        avg=zeros(nFractions,1);
        for fi=1:nFractions
            keep=shape==shapes(si) & method==methods(m) & fraction==d.fractions(fi);
            avg(fi)=mean(rmse(keep));
        end
        plot(100*d.fractions(:),avg,'-o','DisplayName',char(methods(m)));
    end
    title(char(shapes(si))); xlabel('Occluded area (%)'); ylabel('Mean trial RMSE (px)');
    legend('Location','best','Interpreter','none'); grid on
end
print(fig,fullfile(outdir,'tracking_rmse.png'),'-dpng','-r300');
grouped=groupsummary(summary,{'shape','fraction','method'},'mean',{'rmse_px','update_rate'});
writetable(grouped,fullfile(outdir,'summary.csv'));
fid=fopen(fullfile(outdir,'verification.txt'),'w');
assert(fid>=0,'Cannot open verification report.');
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'PASS\nMATLAB %s (%s)\nExecutable: %s\nCommand: matlab -batch "run_experiment"\n', ...
    version,computer,fullfile(matlabroot,'bin','matlab.exe'));
fprintf(fid,'Trial rows: %d\nFrame rows: %d\n',height(summary),height(framesRef));
fprintf(fid,'Maximum absolute x difference (px): %.17g\n',max(abs(estimateX(:)-referenceX(:))));
fprintf(fid,'Maximum absolute y difference (px): %.17g\n',max(abs(estimateY(:)-referenceY(:))));
fprintf(fid,'Maximum absolute RMSE difference (px): %.17g\n',max(abs(rmse-ref.rmse_px)));
fprintf(fid,'Maximum absolute update-rate difference: %.17g\n',max(abs(updateRate-ref.update_rate)));
fprintf(fid,'Frame update mismatches: %d\n',nnz(updates~=referenceUsed));
fprintf('Matched %d reference rows. Results: %s\n',height(summary),outdir);
end

function [tracks,updated]=track_sequence(frames)
% State [x,y,vx,vy], with time in frames and position in pixels.
F=[eye(2) eye(2); zeros(2) eye(2)];
G=[0.5*eye(2); eye(2)]; Q=0.15^2*(G*G');
H=[eye(2) zeros(2)]; R=0.70^2*eye(2);
T=size(frames,3); tracks=zeros(T,2,5); updated=false(T,5);
radius=[];
for k=1:T
    [centroid,fit,score,area,radius]=extract_measurement(frames(:,:,k),radius);
    if k==1
        initialArea=area;
        state=repmat([centroid;0;0],1,5);
        cov=repmat(diag([0.49,0.49,4,4]),1,1,5);
        tracks(1,:,:)=reshape(state(1:2,:),1,2,5);
        updated(1,:)=true;
        continue
    end
    f=area/initialArea;
    obs=repmat(centroid,1,5);
    if f<0.95
        obs(:,2)=NaN;
        obs(:,3:5)=repmat(fit,1,3);
        if f<0.60, obs(:,3)=NaN; end
        if score<0.14, obs(:,5)=NaN; end
    end
    for m=1:5
        x=F*state(:,m); P=F*cov(:,:,m)*F'+Q;
        if all(isfinite(obs(:,m)))
            K=(P*H')/(H*P*H'+R);
            x=x+K*(obs(:,m)-H*x);
            M=eye(4)-K*H;
            P=M*P*M'+K*R*K';
            updated(k,m)=true;
        end
        state(:,m)=x; cov(:,:,m)=P; tracks(k,:,m)=x(1:2)';
    end
end
end

function [centroid,fit,score,area,radius]=extract_measurement(frame,radius)
visible=frame==1;
[y,x]=find(visible); area=numel(x);
centroid=[mean(x);mean(y)];
% A true silhouette pixel borders background and is clear of the screen.
neighbors=ones(3);
edge=visible & conv2(double(visible),neighbors,'same')<9 ...
    & conv2(double(frame==2),neighbors,'same')==0;
[y,x]=find(edge); points=[x y];
if isempty(radius)
    radius=mean(sqrt(sum((points-centroid').^2,2)));
end
fit=[NaN;NaN]; score=0;
if size(points,1)<4, return; end
origin=mean(points,1); delta=points-origin;
b=[2*delta ones(size(x))]\sum(delta.^2,2);
center=origin'+b(1:2);
for iter=1:8
    rays=center'-points;
    lengths=max(sqrt(sum(rays.^2,2)),1e-10);
    J=rays./lengths;
    if cond(J)>1e6, return; end
    step=J\(radius-lengths);
    center=center+step;
    if norm(step)<1e-7, break; end
end
rays=center'-points;
J=rays./max(sqrt(sum(rays.^2,2)),1e-10);
score=min(eig((J'*J)/size(points,1)));
fit=center;
end
