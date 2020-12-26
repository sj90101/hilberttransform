function [tt,nchunk] = adapchunk3old(ff,k,ta,tb,eps)
% adaptive refinement for a given function ff
% return a set of disjoint subintervals on which the input function is well
% resolved by a Legendre expansion of length k to precision eps.
%
if nargin < 2
    k = 16;
end
if nargin < 3
    ta = 0;
    tb = 2*pi;
end
if nargin < 5
    eps = 1e-12;
end
eps_min=1e-8;

% maxdepth = 40;
% eps = 1e-12;
% T = chunkinit(ff,k,ta, tb,eps, maxdepth);
% tt = printtree(T);
% size(tt)
% tt
% tt=sort(unique(tt(1,:)))
% tt=[tt tb];
% nchunk=length(tt)-1
% return
% pause

nchmax = 5000;
 
ifprocess = zeros(nchmax,1);

%       construct legendre nodes and weights, k and k2 of them, as well
%       as the interpolation/coefficients matrices

k2 = k+4;
%[xs,ws] = legeexps(k);
[xs2,~,u2] = lege.exps(k2,'stab');   
[xs2,~,u2] = legeexps(k2); 
%       . . . start chunking

ab = zeros(2,nchmax);


% initial refinement into 2^maxlevel boxes
maxlevel=10;
nblevel=2.^(0:maxlevel);
nboxes=sum(nblevel);
a0 = zeros(1,nboxes);
istartlev = [1 cumsum(nblevel)+1];

% ibox=1;
% levelbox(ibox)=0;
% iparentbox(ibox)=-1;
% ichildbox(:,ibox)=0;
% 
% for i=1:maxlevel
%   istart=istartlev(i+1);
%   iend=istart+nblevel(i+1)-1;
%    
%   iparentbox(istart:iend)=floor(((istart:iend)+0.1)/2);
% end
% 
% for i=1:maxlevel
%   istart=istartlev(i);
%   iend=istart+nblevel(i)-1;
%   ichildbox(1,istart:iend)=2*(istart:iend);
%   ichildbox(2,istart:iend)=2*(istart:iend)+1;
% end
% istart=istartlev(maxlevel+1);
% iend=istart+nblevel(maxlevel+1)-1;
% ichildbox(:,istart:iend)=0;

for i=0:maxlevel
  h=2^(-i);
  istart=istartlev(i+1);
  iend=istart+nblevel(i+1)-1;
  a0(istart:iend)=(0:nblevel(i+1)-1)*h;
end


isgood=zeros(1,nboxes);
% mark good boxes
for i=maxlevel:-1:1
  istart=istartlev(i+1);
  iend=istart+nblevel(i+1)-1;
  h=2^(-i);
  for ibox=istart:iend
    a = a0(ibox);
    ts = ta+a*(tb-ta)+(tb-ta)*h/2*(xs2+1);
    fvals = ff(ts);
    coefs = u2*fvals;
    errs0 = sum(abs(coefs(1:k)).^2);
    errs = sum(abs(coefs(k+1:k2)).^2);
    rmsemax = sqrt(errs/errs0/k);
    if rmsemax < eps
      isgood(ibox)=1;
    end
  end
end

% collect all bad boxes. this will be the initial refinement
nch=0;
for i=maxlevel:-1:1
  istart=istartlev(i+1);
  iend=istart+nblevel(i+1)-1;
  h=2^(-i);
  for ibox=istart:iend
    if ~isgood(ibox) 
      nch=nch+1;
      ab(1,nch)=a0(ibox);
      ab(2,nch)=a0(ibox)+h;
    end
  end
end

a0=[ab(1,1:nch) ab(2,1:nch)];
a0=unique(a0);

nch=length(a0)-1;
ab(1,1:nch)=ta+(tb-ta)*a0(1:nch);
ab(2,1:nch)=[ab(1,2:nch) tb];

% ab(:,1:nch)
% nch
% pause

rmsemax_vec=1e10*ones(1,nchmax);

%ab(1,1)=ta;
%ab(2,1)=tb;
%nch=1;

nchnew=nch;
maxlevel=20;
maxiter_res=1000;
for ijk = 1:maxiter_res

%       loop through all existing chunks, if resolved store, if not split
    ifdone=1;
    for ich=1:nchnew

        if (ifprocess(ich) ~= 1)
            ifprocess(ich)=1;
            a=ab(1,ich);
            b=ab(2,ich);
            

            ts = a + (b-a)*(xs2+1)/2.0;
            fvals = ff(ts);
            
            coefs = u2*fvals;
            errs0 = sum(abs(coefs(1:k)).^2);
            errs = sum(abs(coefs(k+1:k2)).^2);
            rmsemax = sqrt(errs/errs0/k);
            %rmsemax = sqrt(errs/k);
            
            % stop subdividing chunks if the error is not decreasing anymore beyond eps_min
%              if ( rmsemax < eps_min ) && ( rmsemax > 0.9*rmsemax_vec(ich) )
%                  continue   
%              end    
           if rmsemax < eps_min && rmsemax>0.9*rmsemax_vec(ich)
               nlevel = log2(tb-ta)/(b-a);               
               if nlevel > maxlevel
                   continue
               end
           end
            
            rmsemax_vec(ich)=rmsemax;


            %       . . . mark as processed and resolved if less than eps

            if (rmsemax > eps)
              %       . . . if here, not resolved
              %       divide 
                if (nch +1 > nchmax)
                   error('too many chunks')
                end

                ifprocess(ich)=0;
                ifdone=0;
                %       now update the endpoints in ab
                ab(1,ich)=a;
                ab(2,ich)=(a+b)/2;
                
                nch=nch+1;

                ab(1,nch)=(a+b)/2;
                ab(2,nch)=b;
                rmsemax_vec(nch)=rmsemax;
            end
        end
    end
    if ((ifdone == 1) && (nchnew == nch))
        break;
    end
    nchnew=nch;
end

tt = sort(unique(ab(1,1:nch)));
nchunk=length(tt);
tt(nchunk+1)=tb;


end


function T = chunkinit(ff,k,a, b, eps,maxdepth)
root = struct('ab',[a b],'prnt',[],'chld',[]);
T = struct('nlvl',1,'lvp',[0 1],'nodes',root);
k2 = k*2;
[xs2,~,u2] = legeexps(k2);   

nbox=1;
nlvl = 1;
while 1
    if nlvl > maxdepth
        break
    end
    for prnt = T.lvp(nlvl)+1:T.lvp(nlvl+1)
        ab = T.nodes(prnt).ab; a=ab(1); b=ab(2);
        ts = a + (b-a)*(xs2+1)/2.0;
        fvals = ff(ts);

        coefs = u2*fvals;
        errs0 = sum(abs(coefs(1:k)).^2);
        errs = sum(abs(coefs(k+1:k2)).^2);
        rmsemax = sqrt(errs/errs0/k);
        if (rmsemax > eps)
            ab1 = [ a (a+b)/2];
            ab2 = [(a+b)/2 b];

            s1 = struct('ab',ab1,'prnt',prnt,'chld',[]);
            T.nodes = [T.nodes; s1];
            nbox=nbox+1;
            T.nodes(nbox) = s1;
            T.nodes(prnt).chld = [T.nodes(prnt).chld nbox];

            s2 = struct('ab',ab2,'prnt',prnt,'chld',[]);
            T.nodes = [T.nodes; s2];
            nbox=nbox+1;
            T.nodes(nbox) = s2;
            T.nodes(prnt).chld = [T.nodes(prnt).chld nbox];
        end
    end
    nlvl=nlvl+1;
    T.lvp(nlvl+2)=nbox; 
end
T.nlvl = nlvl;

end

function tt=printtree(T)
maxlvl=T.nlvl;

T.lvp
tt=[];
for nlvl=1:maxlvl+1
    for prnt = T.lvp(nlvl)+1:T.lvp(nlvl+1)
        if isempty(T.nodes(prnt).chld) 
            tt=[tt T.nodes(prnt).ab'];
        end
    end
end


end

