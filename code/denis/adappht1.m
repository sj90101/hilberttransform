function [x,w,hf,kk,tt]=adappht1(ff)
% periodic Hilbert transform on adaptive grid
%
% the matrix-vector product is computed directly, which should be replaced
% by a fast algorithm.
%
% The quadrature is also not ideal since it requires the computation of the
% derivative, which could be very large as compared with function values.
%

% use adapchunk for adaptive refinement

[tt,nchunk,kk] = adapchunk3(@(t) ff(t)); 
% b = -2.9;
% [tt1,nchunk1] = adapchunk(@(t) ff(t),k,-pi,b); 
% [tt2,nchunk2] = adapchunk(@(t) ff(t),k,b,pi); 
% tt=[tt1 tt2(2:end)];
% nchunk=nchunk1+nchunk2
%plot(tt,0*tt,'.')
x=zeros(kk*nchunk,1);
w=zeros(kk*nchunk,1);
fprime = zeros(kk*nchunk,1);
fvals = zeros(kk*nchunk,1);

[xs,ws,u,v]=legeexps(kk);

h = diff(tt)/2;
for i =1:nchunk
    ind = (i-1)*kk+(1:kk);
    x(ind) = (tt(i)+tt(i+1))/2 + h(i)*xs;
    w(ind) = ws*h(i);

    fvals(ind) = ff(x(ind));
    fcoefs = u*fvals(ind);
    fpc = legediff(fcoefs);
    fp = v*fpc;
    fprime(ind) = fp/h(i);
end
w=w'/2/pi;
sum(w)-1

n=length(x);

hf=zeros(size(x));
tx = tan(x/2);
% use for loop instead of matrix so that function values are evaluated only
% once.
for i=1:length(x)
    %g = (fvals-fvals(i))./tan((x-x(i))/2);
    g = (fvals-fvals(i))./(tx-tx(i)).*(1+tx*tx(i));
    g(i)=fprime(i)*2;
    hf(i)=w*g;
end
w=w';
% matrix version seems slower.
% g = (fvals-fvals.')./(tx-tx.').*(1+tx.*tx.');  % compute the whole matrix using tx values 
% g(1:n+1:end) = fprime*2; % replace NaN on the diagonal by the correct values
% hf = g*w;
end
