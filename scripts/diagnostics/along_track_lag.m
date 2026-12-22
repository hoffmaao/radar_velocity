%ALONG_TRACK_LAG Along-track offset between every pair of passes, from the radar itself.
%
%   Each pass pair of the surface-coupled products is correlated at
%   along-track shifts of -3..3 columns in 0.25 column steps (coherence in
%   5 x 15 boxes, averaged over 500 m segments, in 20-60 m and 80-200 m of
%   depth) and the peak interpolated. A positive lag [m] means the ice of
%   the first pass is further along the product at the second. Products are
%   registered by GPS position, so the lag holds the ice's own motion and
%   any along-track positioning error. Writes <figs>/along_lag.mat, read by
%   scripts/diagnostics/site_comparison.py. Run on the server.
here = fileparts(mfilename('fullpath')); root = fileparts(fileparts(here));
addpath(root, here, fullfile(root, 'opr_vvel'));
PD=vdef.productDirs(); P=vdef.firnColumn(vdef.defaultParams()); lags=-3:0.25:3; Q=struct([]);
for pn_=vdef.surveyLines()
  pn=pn_{1}; D=load(fullfile(PD.mp_dir,[pn '_multipass03.mat']),'data','pass','param_multipass'); pm=D.param_multipass.multipass;
  if isfield(pm,'pass_en_mask')&&~isempty(pm.pass_en_mask), en=find(pm.pass_en_mask); else, en=1:numel(D.pass); end
  mp=D.pass(pm.baseline_master_idx); if isfield(mp,'surface')&&~isempty(mp.surface), sf=mp.surface(:); else, sf=mp.layers(1).twtt_ref(:); end
  z=vdef.depthFromTwtt(P,mp.time(:)-mean(sf,'omitnan')); Nx=size(D.data,2); al=mp.along_track(:);
  if strcmp(pn,'EAGER_2022_GL1'), disp(fieldnames(mp).'); fprintf('mean dx %.4f m\n',mean(diff(al))); end
  bands=[20 60;80 200]; seg=1:200:Nx; [~,ok]=pass_tide(pn,PD.mp_dir);
  S=struct('name',pn,'pairs',[],'lag',[],'pk',[],'lags',lags,'dx',mean(diff(al)),'along',arrayfun(@(s)mean(al(s:min(s+199,Nx))),seg),'tmid',[],'ref_x',[]);
  for k=1:numel(D.pass), S.tmid(k)=mean(D.pass(k).gps_time,'omitnan'); end
  f=ifftshift((0:Nx-1)-floor(Nx/2))/Nx; n=0;
  for bd=1:2
    r=z>=bands(bd,1)&z<=bands(bd,2); A=D.data(r,:,:); A(~isfinite(A))=0; FA=fft(double(A),[],2); n=0;
    for i=1:numel(en)-1, for j=i+1:numel(en)
      if ~ok(en(i))||~ok(en(j)), continue; end
      by=D.pass(en(j)).ref_y(:)-D.pass(en(i)).ref_y(:); if max(abs(by(isfinite(by))))>10, continue; end
      n=n+1; S.pairs(n,:)=en([i j]); G=zeros(numel(seg),numel(lags)); a=double(A(:,:,i)); pa=movsum(abs(a).^2,15,2);
      for q=1:numel(lags)
        b=ifft(FA(:,:,j).*exp(2i*pi*f*lags(q)),[],2);             % b(x)=s_j(x+lag)
        c=movsum(movsum(b.*conj(a),15,2),5,1); g=abs(c)./sqrt(movsum(pa,5,1).*movsum(movsum(abs(b).^2,15,2),5,1)+eps);
        for s=1:numel(seg), G(s,q)=mean(g(:,seg(s):min(seg(s)+199,Nx)),'all'); end
      end
      for s=1:numel(seg)
        [pk,m]=max(G(s,:)); if m>1&&m<numel(lags), y=G(s,m-1:m+1); d=.5*(y(1)-y(3))/(y(1)-2*y(2)+y(3)); else, d=NaN; end
        S.lag(s,n,bd)=(lags(m)+d*0.25)*S.dx; S.pk(s,n,bd)=pk;
      end
    end, end
  end
  fprintf('%s done, %d pairs\n',pn,n); if isempty(Q), Q=S; else, Q(end+1)=S; end
end
save(vdef.figureDir('along_lag.mat'),'Q','-v7');
