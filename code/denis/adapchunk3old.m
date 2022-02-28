function [tt,nchunk,k2] = adapchunk3old(ff,k,ta,tb,eps)
% adaptive refinement for a given function ff
% return a set of disjoint subintervals on which the input function is well
% resolved by a Legendre expansion of length k to precision eps.
%
if nargin < 2
    k = 16;
end
if nargin < 3
    ta = -pi;
    tb =  pi;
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
 


% construct legendre nodes and the interpolation/coefficients matrices

k2 = k+4;
%[xs2,~,u2] = lege.exps(k2,'stab');   
[xs2,~,u2] = legeexps(k2); 

ab = zeros(2,nchmax);
adjs = zeros(2,nchmax);
ifclosed = 1;


% initial refinement into 2^maxlevel boxes
maxlevel=8;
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


isgood=ones(1,nboxes);
% mark bad boxes
for i=maxlevel:-1:1
  istart=istartlev(i+1);
  iend=istart+nblevel(i+1)-1;
  h=2^(-i);
  for ibox=istart:iend
    a = a0(ibox);
    ts = ta+(tb-ta)*(a+h/2*(xs2+1));
    fvals = ff(ts);
    coefs = u2*fvals;
    errs0 = sum(abs(coefs(1:k)).^2);
    errs = sum(abs(coefs(k+1:k2)).^2);
    rmsemax = sqrt(errs/errs0/(k2-k));
    if rmsemax > eps
      isgood(ibox)=0;
    end
  end
end

% collect all bad boxes. this will be the initial refinement
nch=0;
hmin=2^(-maxlevel-2);
for i=maxlevel:-1:1
  istart=istartlev(i+1);
  iend=istart+nblevel(i+1)-1;
  h=2^(-i);
  for ibox=istart:iend
    if ~isgood(ibox) && isempty(find(abs(ab(1,1:nch)-a0(ibox))<hmin))
      nch=nch+1;
      ab(1,nch)=a0(ibox);
      ab(2,nch)=a0(ibox)+h;
    end
  end
end

nch

a0=[0 ab(1,1:nch) ab(2,1:nch)];
a0=unique(a0);

nch=length(a0)-1;
ab(1,1:nch)=ta+(tb-ta)*a0(1:nch);
ab(2,1:nch)=[ab(1,2:nch) tb];


if nch == 1
    adjs(1,nch)=-1;
    adjs(2,nch)=-1;
else

    for i=1:nch
        adjs(1,i)=i-1;
        adjs(2,i)=i+1;
    end
    if i==nch && ifclosed == 1
        adjs(2,nch) = 1;
    end
    if i==nch && ifclosed == 0
        adjs(2,nch) = -1;
    end
    if i==1 && ifclosed ==1
        adjs(1,1)=nch;
    end
    if i==1 && ifclosed == 0
        adjs(1,1) = -1;
    end
end

nch

% end of initial refinement

rmsemax_vec=1e10*ones(1,nchmax);
ifprocess = zeros(nchmax,1);
nchnew=nch;
%maxlevel=20;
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
            rmsemax = sqrt(errs/errs0/(k2-k));
            
            % stop subdividing chunks if the error is not decreasing anymore beyond eps_min
             if ( rmsemax < eps_min ) && ( rmsemax > 0.9*rmsemax_vec(ich) )
                 continue   
             end    
%            if rmsemax < eps_min && rmsemax>0.9*rmsemax_vec(ich)
%                nlevel = log2(tb-ta)/(b-a);               
%                if nlevel > maxlevel
%                    continue
%                end
%            end
            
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
                if ((nch == 1) && (ifclosed > 0))
                    adjs(1,nch)=2;
                    adjs(2,nch)=2;
                    adjs(1,nch+1)=1;
                    adjs(2,nch+1)=1;
                end

                if (nch > 1)
                    iold2=adjs(2,ich);
                    adjs(2,ich)=nch+1;
                    if (iold2 > 0)
                        adjs(1,iold2)=nch+1;
                    end	
                    adjs(1,nch+1)=ich;
                    adjs(2,nch+1)=iold2;

                end		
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


% if necessary divide further to achieve level restriction property

maxiter_adj=1000;
for ijk = 1:maxiter_adj

    nchold=nch;
    ifdone=1;
    for i = 1:nchold
        i1=adjs(1,i);
        i2=adjs(2,i);

%       calculate chunk lengths

        a=ab(1,i);
        b=ab(2,i);
        rlself = b-a;

        rl1=rlself;
        rl2=rlself;

        if (i1 > 0)
            a1=ab(1,i1);
            b1=ab(2,i1);
            rl1 = b1-a1;
        end
        if (i2 > 0)
            a2=ab(1,i2);
            b2=ab(2,i2);
            rl2 = b2-a2;
        end

%       only check if self is larger than either of adjacent blocks,
%       iterating a couple times will catch everything

        sc = 2.05d0;
        if (rlself > sc*rl1 || rlself > sc*rl2)

%       split chunk i now

            if (nch + 1 > nchmax)
                error('too many chunks')
            end

	 
            ifdone=0;
            a=ab(1,i);
            b=ab(2,i);
            ab2=(a+b)/2;

            i1=adjs(1,i);
            i2=adjs(2,i);
%        
            adjs(1,i) = i1;
            adjs(2,i) = nch+1;

%       . . . first update nch+1

            adjs(1,nch+1) = i;
            adjs(2,nch+1) = i2;

 %       . . . if there's an i2, update it

            if (i2 > 0)
                adjs(1,i2) = nch+1;
            end

            nch=nch+1;
            ab(1,i)=a;
            ab(2,i)=ab2;

            ab(1,nch)=ab2;
            ab(2,nch)=b;
        end
    end

    if (ifdone == 1)
        break;
    end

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

