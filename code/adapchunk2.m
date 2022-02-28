function [tt,nchunk] = adapchunk2(ff,k,ta,tb,eps)
% adaptive refinement for a given function ff
% add the level restriction
% created and modified by Shidong Jiang on 12/20/2020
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
    eps = 2e-13;
end

ifclosed = 1;

nchmax = 10000;
 
ifprocess = zeros(nchmax,1);

%       construct legendre nodes and weights, k and 2k of them, as well
%       as the interpolation/coefficients matrices

k2 = k+4;
[xs,ws] = legeexps(k);
[xs2,~,u2] = legeexps(k2);   

%       . . . start chunking

ab = zeros(2,nchmax);
adjs = zeros(2,nchmax);
ab(1,1)=ta;
ab(2,1)=tb;
nch=1;
adjs(1,1)=-1;
adjs(2,1)=-1;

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

            ts = (a+b)/2+(b-a)*xs2/2;
            fvals = ff(ts);
            
            coefs = u2*fvals;
            errs0 = sum(abs(coefs(1:k)).^2);
            errs = sum(abs(coefs(k+1:k2)).^2);
            rmsemax = sqrt(errs/errs0/k);
            rmsemax = sqrt(errs/k);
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

tt = sort(ab(1,1:nch));
tt(nch+1) = tb;
nchunk = nch;

end


