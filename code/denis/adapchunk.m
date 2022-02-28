function [tt,nchunk] = adapchunk(ff,k,ta,tb,eps)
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

nchmax = 10000;
 
ifprocess = zeros(nchmax,1);

%       construct legendre nodes and weights, k and k2 of them, as well
%       as the interpolation/coefficients matrices

k2 = k*2;
%[xs,ws] = legeexps(k);
[xs2,~,u2] = legeexps(k2);   

%       . . . start chunking

ab = zeros(2,nchmax);
rmsemax_vec=1e10*ones(1,nchmax);


ab(1,1)=ta;
ab(2,1)=tb;
nch=1;

nchnew=nch;

maxiter_res=10000;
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
            if ( rmsemax < eps_min ) && ( rmsemax > 0.5*rmsemax_vec(ich) )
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

tt = sort(ab(1,1:nch));
tt(nch+1) = tb;
nchunk = nch;

end


