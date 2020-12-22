function testpht0

clear;

% test the adaptive code
[hf,aerr,rerr,dt] = adappht0;

disp(['time using adaptive grid with direct evaluation is ',num2str(dt), ' seconds'])
disp(['absolute error using adaptive grid is ',num2str(aerr)])
disp(['relative error using adaptive grid is ',num2str(rerr)])


% test the FFT code

% allocate N equispaced points
N = 2^24;
h = 2*pi/N;
x = (0:N-1)*h;

% evaluate the function at N equispaced points
u = ff(x);
t1 = cputime;
hfcomp = fftpht(u); % use the FFT to evaluate the Hilbert transform of f
dt = cputime - t1;


hftrue = 1i*fp(x)-1i*fm(x);
c = sum(hftrue)/N;
hftrue = hftrue-c; % true value of the Hilbert transform

norm(hftrue, Inf);
aerr = norm((hfcomp-hftrue)./hftrue,Inf); % pointwise relative error
rerr = norm(hfcomp-hftrue)/norm(hftrue); % relative l2 error

disp ' ';
disp(['number of equispaced points in FFT= ',num2str(N)])
disp(['time using FFT is ',num2str(dt), ' seconds'])
disp(['absolute error using FFT is ',num2str(aerr)])
disp(['relative error using FFT is ',num2str(rerr)])

function [hf,aerr,rerr,dt]=adappht0
% periodic Hilbert transform on adaptive grid
% the matrix-vector product is computed directly, which should be replaced
% by a fast algorithm.
% The quadrature is also not ideal since it requires the computation of the
% derivative, which could be very large as compared with function values.
%
% the adaptive construction relies on the software package "chebfun" by
% Nick Trefethen at Oxford.
%
f = chebfun(@(x) ff(x), [-pi, pi], 'splitting', 'on', 'minsamples',33);

fprime = chebfun(diff(f),[-pi,pi], 'splitting', 'on', 'minsamples',33);

tt = fprime.domain;
nt = length(tt)-1;

nmin = 32;

x=[];w=[];
for k =1:nt
    [xx, ww] = legpts(max(length(fprime.funs{k}),nmin),[tt(k),tt(k+1)]);
    x = [x; xx]; w = [w ww];
end
w=w/2/pi;
sum(w)-1

n=length(x);
% in matlab, it's always better to replace for loops by direct matrix or
% vector manipulations - the so-called vectorization of the code!
% hf1=0*x;
% tic
% for i=1:length(x)
%     g=(ff(x)-ff(x(i)))./tan((x-x(i))/2);
%     g(i)=fp(x(i))*2;
%     hf1(i)=w*g;
% end
% toc
disp(['number of  points = ',num2str(n)])

t1=cputime;

[t,tp] = ndgrid(x,x); % t, tp are both matrices now
g = (ff(t)-ff(tp))./tan((t-tp)/2); % compute the whole matrix
g(1:n+1:end) = fprime(x)*2; % replace NaN on the diagonal by the correct values
hf = g*w'; % matrix-vector product to evaluate the integral at all points

dt=cputime-t1;


hft = 1i*fp(x)-1i*fm(x);
c = w*hft;
hft = hft-c; % true value of the Hilbert transform

norm(hft, Inf);
aerr = norm((hf-hft)./hft,Inf); % pointwise relative error
rerr = norm(hf-hft)/norm(hft); % relative l2 error

function u=fp(x)
s1 = 1e-3;
p1 = 10-1i*s1;

s2 = 1e-4;
p2 = -10-1i*s2;

c1 = s1.^(3/2);
c2 = s2.^(3/2);

u = c1./(tan(x/2)-p1)+c2./(tan(x/2)-p2);

function u=fm(x)

s3 = 1e-5;
p3 = 1i*s3;
p4 = 1i;

cm = sqrt(s3);

u = cm./(sqrt(1i*(tan(x/2)-p3)).*sqrt(1i*(tan(x/2)-p4)));

function y=ff(x)
y = fp(x) + fm(x);

