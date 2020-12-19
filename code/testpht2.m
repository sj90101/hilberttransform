function testpht2

clear;

% test the adaptive code
t1=cputime;
[x,w,hfcomp] = adappht2(@(t) ff(t));
dt=cputime-t1;

N = length(x);
hftrue = 1i*fp(x)-1i*fm(x);
c = w'*hftrue;
hftrue = hftrue-c; % true value of the Hilbert transform

aerr = norm((hfcomp-hftrue)./hftrue,Inf); % pointwise relative error
rerr = norm(hfcomp-hftrue)/norm(hftrue); % relative l2 error

disp(['number of  points = ',num2str(N)])
disp(['time using adaptive grid with direct evaluation is ',num2str(dt), ' seconds'])
disp(['pointwise relative error using adaptive grid is ',num2str(aerr)])
disp(['relative L2 error using adaptive grid is ',num2str(rerr)])


% test the FFT code

% allocate N equispaced points
N = 2^25;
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

s2 = 1e-4;
p2 = -10-1i*s2;

c1 = s1.^(3/2);
c2 = s2.^(3/2);

u = c1./(tan(x/2)-p1)+c2./(tan(x/2)-p2);
end

function u=fm(x)

s3 = 1e-5;
p3 = 1i*s3;
p4 = 1i;

cm = sqrt(s3);

u = cm./(sqrt(1i*(tan(x/2)-p3)).*sqrt(1i*(tan(x/2)-p4)));
end

function y=ff(x)
y = fp(x) + fm(x);
end
