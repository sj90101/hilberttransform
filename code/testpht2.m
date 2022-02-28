function testpht2

clear;

% test the adaptive code
t1=cputime;
[x,w,hfcomp,kk,tt] = adappht2(@(t) ff(t));
dt=cputime-t1;

h = diff(tt);
disp(['minimum chunk size is ',num2str(min(h))])
disp ' '

N = length(x);
hftrue = 1i*fp(x)-1i*fm(x);
c = w'*hftrue;
hftrue = hftrue-c; % true value of the Hilbert transform

aerr = norm((hfcomp-hftrue)./hftrue,Inf); % pointwise relative error
rerr = norm(hfcomp-hftrue)/norm(hftrue); % relative l2 error
%plot(x,hfcomp,'r.')
disp(['number of adaptive grid points = ',num2str(N)])
disp(['time using adaptive grid with direct evaluation is ',num2str(dt), ' seconds'])
disp(['pointwise relative error using adaptive grid is ',num2str(aerr)])
disp(['relative L2 error using adaptive grid is ',num2str(rerr)])

N = 2^20;
h = 2*pi/N;
x = (0:N-1)*h+h/3;
x = mod(x,2*pi)-pi;
t1 = cputime;
hval = phteval(x,kk,tt,hfcomp); % evaluate H[f] at arbitrary specified points
dt = cputime - t1;
%hold on;
%plot(x,hval,'r.')

hftrue = 1i*fp(x)-1i*fm(x);
hftrue = hftrue-c; % true value of the Hilbert transform

perr = abs((hval-hftrue)./hftrue);
tmp = find(perr>1e-11);
aerr = norm((hval-hftrue)./hftrue,Inf); % pointwise relative error
semilogy(x,perr)

rerr = norm(hval-hftrue)/norm(hftrue); % relative l2 error
disp ' '
disp(['number of extra sampling points = ',num2str(N)])
disp(['time on the evaluation of extra points is ',num2str(dt), ' seconds'])
disp(['pointwise relative error on extra points is ',num2str(aerr)])
disp(['relative L2 error on extra points is ',num2str(rerr)])

% test the FFT code

% allocate N equispaced points
N = 2^22;
h = 2*pi/N;
x = (0:N-1)*h;

t1 = cputime;
u = ff(x); % evaluate the function at N equispaced points
%plot(x,real(u),'r',x,imag(u),'b')
hfcomp = fftpht(u); % use the FFT to evaluate the Hilbert transform of f
dt = cputime - t1;

hftrue = 1i*fp(x)-1i*fm(x);
c = sum(hftrue)/N;
hftrue = hftrue-c; % true value of the Hilbert transform

aerr = norm((hfcomp-hftrue)./hftrue,Inf); % pointwise relative error
rerr = norm(hfcomp-hftrue)/norm(hftrue); % relative l2 error

disp ' ';
disp(['number of equispaced points in FFT= ',num2str(N)])
disp(['time using FFT is ',num2str(dt), ' seconds'])
disp(['pointwise relative error using FFT is ',num2str(aerr)])
disp(['relative L2 error using FFT is ',num2str(rerr)])
end


% test functions
function u=fp(x)
s1 = 1e-3;
p1 = 10-1i*s1;

s2 = 1e-3;
p2 = -10-1i*s2;

c1 = 1;s1.^(3/2);
c2 = 1;s2.^(3/2);

u = c1./(tan(x/2)-p1)+c2/1e24./(tan(x/2)-p2).^8;
end

function u=fm(x)

s3 = 1e-16;
p3 = 1i*s3;
p4 = 1i;

cm = 1;sqrt(s3);
u = cm./(sqrt(1i*(tan(x/2)-p3)).*sqrt(1i*(tan(x/2)-p4)));
end

function y=ff(x)
y = fp(x)+fm(x);
end
%
%
%
function hval = phteval(xval,kk,tt,hf)
% evaluate H[f] at xval via interpolation
% xval is a row vector.

nchunk = length(tt)-1;
h = diff(tt)/2;
% U converts function values to Legendre series coefficients
[~,~,U,~]=legeexps(kk); 

[xs,I]=sort([tt xval]);
[~, Iinv]=sort(I);

% nc(i) is the number of points in the ith chunk
nc = diff(Iinv(1:nchunk+1))-1; 

is = 0;
hval = zeros(size(xval));
for i=1:nchunk
    if nc(i) > 0
        xi = xs(Iinv(i)+(1:nc(i)))';
        xi = ( xi - (tt(i)+tt(i+1))/2 )/h(i);
        ind = (i-1)*kk+1:i*kk;
        coefs = U*hf(ind);
        A = legepols(xi,kk-1);
        hval(is+(1:nc(i))) = A*coefs;
        is = is+nc(i);
    end
end

[~,I]=sort(xval);
[~,Iinv]=sort(I);
hval = hval(Iinv);
end
