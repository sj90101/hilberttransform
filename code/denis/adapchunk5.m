function [tt,nchunk,k2] = adapchunk5(ff,k,ta,tb,eps,maxlevel,ifrestricted)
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
ifclosed = 1;

nchmax = 5000;
 
% construct legendre nodes and the interpolation/coefficients matrices

k2 = k+4;   
[xs2,~,u2] = legeexps(k2); 

ab = zeros(2,nchmax);
rmsemax_vec_init=1e10*ones(1,nchmax);
rmsemax_vec=1e10*ones(1,nchmax);
ifprocess = zeros(nchmax,1);


% initial refinement into 2^maxlevel boxes
nblevel=2.^(0:maxlevel); 
nboxes=sum(nblevel);
a0 = zeros(1,nboxes); 
istartlev = [1 cumsum(nblevel)+1];


isgood=ones(1,nboxes);
nch=0;
hmin=2^(-maxlevel-2);
% mark bad boxes for further subdivision
for i=maxlevel:-1:1
    h=2^(-i);
    istart=istartlev(i+1);
    iend=istart+nblevel(i+1)-1;
    % use [0,1] to avoid round-off errors
    a0(istart:iend)=(0:nblevel(i+1)-1)*h; % left side of the box ibox on [0,1]
    for ibox=istart:iend
        if (i<maxlevel) && (~isgood(istartlev(i+2)+(ibox-istart)*2) || ~isgood(istartlev(i+2)+(ibox-istart)*2+1))
            isgood(ibox)=0;
        else
            a = a0(ibox);
            ts = ta+(tb-ta)*(a+h/2*(xs2+1));
            fvals = ff(ts);
            coefs = u2*fvals;
            errs0 = sum(abs(coefs(1:k)).^2);
            errs = sum(abs(coefs(k+1:k2)).^2);
            rmsemax = sqrt(errs/errs0/(k2-k));
            if rmsemax > eps
                isgood(ibox)=0;
                if isempty(find(abs(ab(1,1:nch)-a0(ibox))<hmin,1))
                    nch=nch+1;
                    ab(1,nch)=a0(ibox);
                    ab(2,nch)=a0(ibox)+h;
                    rmsemax_vec_init(nch)=rmsemax;
                end
            end
        end
    end
end



a0=[0 ab(1,1:nch) ab(2,1:nch) 1];
a0=unique(a0);

nch_old=nch; ab_old=ab;

nch=length(a0)-1;
ab(1,1:nch)=a0(1:nch);
ab(2,1:nch)=a0(2:nch+1);

% Subdivide bad boxes and mark good boxes that don't need any processing 
i=1;
while i<=nch
    ii=find(abs(ab_old(1,1:nch_old)-ab(1,i))<hmin,1); % find an old index of a bad box
    if isempty(ii) % if the box is good (not found) - no further processing needed for it
         ifprocess(i)=1;
         i=i+1;
    else
        % Split a bad box for further processing
        a=ab(1,i);
        b=ab(2,i);

        %ab(1,i)=a;
        ab(2,i)=(a+b)/2;
        
        ab(:,i+2:nch+1)=ab(:,i+1:nch); % shift all the boxes idences after ith by 1 to the rigth
        
        ab(1,i+1)=(a+b)/2;
        ab(2,i+1)=b;
        rmsemax_vec(i:i+1)=rmsemax_vec_init(ii); 

        nch=nch+1;
        i=i+2;
    end 
end

ab(1,1:nch)=ta+(tb-ta)*ab(1,1:nch);
ab(2,1:nch)=[ab(1,2:nch) tb];




% adjs list is needed to guarantee the level restriction property
% an adaptive refinement is level restricted if l_i/l_{adj} is 
% on [1/2,2], where l_i is the length of the ith subinterval, l_{adj}
% is the length of its neighbor subintervals.
%
adjs = -1*ones(2,nch);
if nch > 1
    adjs(1,2:nch)=1:nch-1;
    adjs(2,1:nch-1)=2:nch;
end
if ifclosed == 1
    adjs(1,1)=nch;
    adjs(2,nch) = 1;
end
% end of initial refinement


% start of adaptive refinement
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

ifdone=0;
while ~ifdone

    ifdone=1;
    for i = 1:nch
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
            ab(2,i)=(a+b)/2;

            ab(1,nch)=(a+b)/2;
            ab(2,nch)=b;
        end
    end

end
end % end of ifrestricted statement

tt = sort(unique(ab(1,1:nch)));
nchunk=length(tt);
tt(nchunk+1)=tb;


end
