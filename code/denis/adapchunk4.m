function [tt,nchunk,k2] = adapchunk4(ff,k,ta,tb,eps,maxlevel,ifrestricted)
% adaptive refinement for a given function ff
% return a set of disjoint subintervals on which the input function is well
% resolved by a Legendre expansion of length k2 to precision eps.
%
% last modified by Shidong Jiang on 12/27/2020
% the best version so far.
%
if nargin < 2
    k = 16;
end
if nargin < 3
    ta = -pi;
    tb =  pi;
end
if nargin < 5
    eps = 1e-11;
end
if nargin < 6
    maxlevel = 10;
end
if nargin < 7
    ifrestricted = 1;
end

eps_min=1e-8;


nchmax = 5000;
 
% construct legendre nodes and the interpolation/coefficients matrices

k2 = k+4;   
[xs2,~,u2] = legeexps(k2); 

ab = zeros(2,nchmax);
adjs = zeros(2,nchmax);
ifclosed = 1;


% initial refinement into 2^maxlevel boxes
nblevel=2.^(0:maxlevel);
nboxes=sum(nblevel);
a0 = zeros(1,nboxes); 
istartlev = [1 cumsum(nblevel)+1];

for i=0:maxlevel
  h=2^(-i);
  istart=istartlev(i+1);
  iend=istart+nblevel(i+1)-1;
  % use [0,1] to avoid round-off errors
  a0(istart:iend)=(0:nblevel(i+1)-1)*h;
end

isgood=ones(1,nboxes);
% mark bad boxes
for i=maxlevel:-1:1
  istart=istartlev(i+1);
  h=2^(-i);
  ts = zeros(nblevel(i+1)*k2,1);
  for j=1:nblevel(i+1)
      a=a0(istart+j-1);
      ind=(j-1)*k2+1:j*k2;
      ts(ind) = ta+(tb-ta)*(a+h/2*(xs2+1));
  end
  fvals = ff(ts);
  for j=1:nblevel(i+1)
    ind = (j-1)*k2+1:j*k2;
    coefs = u2*fvals(ind);
    errs0 = sum(abs(coefs(1:k)).^2);
    errs = sum(abs(coefs(k+1:k2)).^2);
    rmsemax = sqrt(errs/errs0/(k2-k));
    if rmsemax > eps
      ibox = istart+j-1;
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
    if ~isgood(ibox) && isempty(find(abs(ab(1,1:nch)-a0(ibox))<hmin,1))
      nch=nch+1;
      ab(1,nch)=a0(ibox);
      ab(2,nch)=a0(ibox)+h;
    end
  end
end

%nch

a0=[0 ab(1,1:nch) ab(2,1:nch)];
a0=unique(a0);

nch=length(a0)-1;
ab(1,1:nch)=ta+(tb-ta)*a0(1:nch);
ab(2,1:nch)=[ab(1,2:nch) tb];

% adjs list is needed to guarantee the level restriction property
% an adaptive refinement is level restricted if l_i/l_{adj} is 
% on [1/2,2], where l_i is the length of the ith subinterval, l_{adj}
% is the length of its neighbor subintervals.
%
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

%nch

% end of initial refinement

% start of adaptive refinement
rmsemax_vec=1e10*ones(1,nchmax);
ifprocess = zeros(nchmax,1);
nchnew=nch;

maxiter_res=1000;
for ijk = 1:maxiter_res

% loop through all existing chunks, if resolved store, if not split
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
% end of adaptive refinement

% if necessary divide further to achieve level restriction property
if ifrestricted == 1
    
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
end % end of ifrestricted statement

tt = sort(unique(ab(1,1:nch)));
nchunk=length(tt);
tt(nchunk+1)=tb;


end
