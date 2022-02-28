function [tt,nchunk,k2] = adapchunk3(ff,k,ta,tb,eps,nch)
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
    eps = 1e-11;
end
if nargin < 6
    nch = 256;
end

eps_min=1e-8;


nchmax = 5000;

% construct legendre nodes and the interpolation matrix

k2 = k+4;
[xs2,~,u2] = legeexps(k2); 

ab = zeros(2,nchmax);

% divide the whole interval into nch subintervals
% nch should be chosen such that a0 have no round-off errors.
h = 1/nch;
a0 = (0:nch-1)/nch;

ab(1,1:nch)=ta+(tb-ta)*a0;
ab(2,1:nch)=[ab(1,2:nch) tb];

% end of the initial refinement

rmsemax_vec=1e10*ones(1,nchmax);

ifprocess = zeros(nchmax,1);
nchnew=nch;
%maxlevel=20;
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
%            if rmsemax < eps_min && rmsemax>0.9*rmsemax_vec(ich)
%                nlevel = log2(tb-ta)/(b-a);               
%                if nlevel > maxlevel
%                    continue
%                end
%            end
            
            rmsemax_vec(ich)=rmsemax;


            % . . . mark as processed and resolved if less than eps

            if (rmsemax > eps)
              %  . . . if here, not resolved
              %  divide 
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


