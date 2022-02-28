function testpht1

close all

% test the adaptive code
t1=cputime;
[x,w,hfcomp,kk,tt] = adappht1(@(t) ff(t));
dt=cputime-t1;

h = diff(tt);
disp(['minimum chunk size is ',num2str(min(h))])
disp ' '

N = length(x);
hftrue = 1i*fp(x)-1i*fm(x);
c = w'*hftrue;
hftrue = hftrue-c; % true value of the Hilbert transform

ftrue=ff(x);
fc=w'*ftrue

semilogy(x,abs(hftrue),'.-',x,abs((hfcomp-hftrue)./hftrue),'.-')
% Itmp=find(abs((hfcomp-hftrue)./hftrue)>1d-10)
% x(Itmp)
% ff(x(Itmp))
% pause
perr = norm((hfcomp-hftrue)./hftrue,Inf); % pointwise relative error
merr = norm(hfcomp-hftrue,Inf)/norm(hftrue); % relative infinity error
rerr = norm(hfcomp-hftrue)/norm(hftrue); % relative l2 error

disp(['number of adaptive points = ',num2str(N)])
disp(['time using adaptive grid with direct evaluation is ',num2str(dt), ' seconds'])
disp(['pointwise relative error using adaptive grid is ',num2str(perr)])
disp(['relative maximum error using adaptive grid is ',num2str(merr)])
disp(['relative L2 error using adaptive grid is ',num2str(rerr)])

% U converts function values to Legendre series coefficients
[~,~,U,~]=legeexps(kk); 
hfcoefs = zeros(N,1);
nchunk = length(tt)-1;
for i=1:nchunk
    ind = (i-1)*kk+1:i*kk;
    hfcoefs(ind) = U*hfcomp(ind);
end

Ne = 2^20;
h = 2*pi/Ne;
xe = (1:Ne-1)*h+h/3;
xe = mod(xe, 2*pi) - pi;
t1 = cputime;
hval = phteval(xe,kk,tt,hfcoefs); % evaluate H[f] at arbitrary specified points
dt = cputime - t1;

hftrue = 1i*fp(xe)-1i*fm(xe);
hftrue = hftrue-c; % true value of the Hilbert transform

hold on;
grid on;
semilogy(xe,abs((hval-hftrue)./hftrue),'.-k')
legend('abs(H(f))','rel.error','rel.error Interpolation')

perr = norm((hval-hftrue)./hftrue,Inf); % pointwise relative error
merr = norm(hval-hftrue,Inf)/norm(hftrue); % relative infinity error
rerr = norm(hval-hftrue)/norm(hftrue); % relative l2 error
disp ' '
disp(['number of extra sampling points = ',num2str(N)])
disp(['time using adaptive grid with direct evaluation is ',num2str(dt), ' seconds'])
disp(['pointwise relative error on extra sampling points is ',num2str(perr)])
disp(['relative maximum error on extra sampling points is ',num2str(merr)])
disp(['relative L2 error on extra sampling points is ',num2str(rerr)])

% run adappht1 many times to see the propagation of the error
Nit = 11;
for iter=1:Nit
    N = length(x);
    [~,~,U,~]=legeexps(kk); 
    hfcoefs = zeros(N,1);
    nchunk = length(tt)-1;
    for i=1:nchunk
        ind = (i-1)*kk+1:i*kk;
        hfcoefs(ind) = U*hfcomp(ind);
    end
    t1=cputime;
    [x1,w1,hfcomp,kk1,tt1] = adappht1(@(t) phteval(t,kk,tt,hfcoefs));
    dt = cputime-t1
    x=x1;
    w=w1;
    kk=kk1;
    tt=tt1;
end

N = length(x);
[~,~,U,~]=legeexps(kk); 
hfcoefs = zeros(N,1);
nchunk = length(tt)-1;
for i=1:nchunk
    ind = (i-1)*kk+1:i*kk;
    hfcoefs(ind) = U*hfcomp(ind);
end
N = 2^20;
h = 2*pi/N;
x = (1:N-1)*h+h/3;
x = mod(x, 2*pi) - pi;
t1 = cputime;
fcomp = phteval(x,kk,tt,hfcoefs); % evaluate H[f] at arbitrary specified points
dt = cputime - t1;

ftrue = ff(x);
ftrue = ftrue - fc;
perr = norm((fcomp-ftrue)./ftrue,Inf);
disp(['after applying the PHT ',num2str(Nit+1), ' times, pointwise relative error is ',num2str(perr)])




% test the FFT code

% allocate N equispaced points
N = 2^22;
h = 2*pi/N;
x = (0:N-1)*h-pi;

t1 = cputime;
u = ff(x); % evaluate the function at N equispaced points
hfcomp = fftpht(u); % use the FFT to evaluate the Hilbert transform of f
dt = cputime - t1;


hftrue = 1i*fp(x)-1i*fm(x);
c = sum(hftrue)/N;
hftrue = hftrue-c; % true value of the Hilbert transform

perr = norm((hfcomp-hftrue)./hftrue,Inf); % pointwise relative error
merr = norm(hfcomp-hftrue,Inf)/norm(hftrue); % relative infinity error
rerr = norm(hfcomp-hftrue)/norm(hftrue); % relative  l2 error

% figure(2)
% semilogy(x,abs(hftrue),'.-',x,abs(hfcomp),'.-',x,abs((hfcomp-hftrue)./hftrue),'.-')
% legend('H(f) true','H(f) FFT','rel.error','rel.error Interpolatio')
% figure(3)
% semilogy(-N/2+1:N/2, fftshift(abs(fft(u))))

disp ' ';
disp(['number of equispaced points in FFT= ',num2str(N)])
disp(['time using FFT is ',num2str(dt), ' seconds'])
disp(['pointwise relative error using FFT is ',num2str(perr)])
disp(['relative maximum error using FFT is ',num2str(merr)])
disp(['relative L2 error using FFT is ',num2str(rerr)])
end




% test functions
function u=fp(x)
s1 = 1e-3;
p1 = 10-1i*s1;

s2 = 1e-3;
p2 = -10-1i*s2;

c1 = 1; s1.^(3/2);
c2 = 1; s2.^(3/2);

%u = c1./(tan(x/2)-p1)+c2./(tan(x/2)-p2);
u = c1./(tan(x/2)-p1)+c2/10^24./(tan(x/2)-p2).^8;
end

function u=fm(x)

s3 = 1e-16;
p3 = 1i*s3;
p4 = 1i;

cm = 1; %sqrt(s3);

u = cm./(sqrt(1i*(tan(x/2)-p3)).*sqrt(1i*(tan(x/2)-p4)));
end


function y=ff(x)
y = fp(x) + fm(x);
end
%
%
%
function hval = phteval(xval,kk,tt,hfcoefs)
% evaluate H[f] at xval via interpolation
% xval is a row vector.

nchunk = length(tt)-1;
h = diff(tt)/2;

if size(xval,2)>size(xval,1)
    [xs,I]=sort([tt xval]);
else
    [xs,I]=sort([tt xval']);
end
[~, Iinv]=sort(I);

% nc(i) is the number of points in the ith chunk
nc = diff(Iinv(1:nchunk+1))-1; 
I = find(nc > 0);
is = 0;
hval = zeros(size(xval));

for i=I
    xi = xs(Iinv(i)+(1:nc(i)))';
    xi = (xi - (tt(i)+tt(i+1))/2)/h(i);
    ind = (i-1)*kk+1:i*kk;
    A = legepols(xi,kk-1);
    hval(is+(1:nc(i))) = A*hfcoefs(ind);
    is = is+nc(i);
end

[~,I]=sort(xval);
[~,Iinv]=sort(I);
hval = hval(Iinv);
end

