function [x,w,hf]=adappht2(ff)
% periodic Hilbert transform on adaptive grid
%
% the matrix-vector product is computed directly, which should be replaced
% by a fast algorithm.
%
% The quadrature is also not ideal since it requires the computation of the
% derivative, which could be very large as compared with function values.
%

% use adapchunk for adaptive refinement
k = 16;
[tt,nchunk] = adapchunk(@(t) ff(t),k,-pi,pi); 
nchunk
kk = k+4;
x=zeros(kk*nchunk,1);
w=zeros(kk*nchunk,1);
fprime = zeros(kk*nchunk,1);
fvals = zeros(kk*nchunk,1);

[xs,ws,u,v]=legeexps(kk);

for i =1:nchunk
    c = (tt(i+1)-tt(i))/2;
    ind = (i-1)*kk+(1:kk);
    x(ind) = tt(i) + c*(xs+1);
    w(ind) = ws*c;

    fvals(ind) = ff(x(ind));
    fcoefs = u*fvals(ind);
    fpc = legediff(fcoefs);
    fp = v*fpc;
    fprime(ind) = fp/c;
end
w=w/2/pi;
sum(w)-1

n=length(x);

hf=0*x;
% use for loop instead of matrix so that function values are evaluated only
% once.
for i=1:length(x)
    g=(fvals-fvals(i))./tan((x-x(i))/2);
    g(i)=fprime(i)*2;
    hf(i)=w'*g;
end

end
