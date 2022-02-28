function h=fftpht(f)
% periodic Hilbert transform using FFT
% f is a row vector

n = length(f);

% sigma is the symbol of the hilbert transform
sigma = 1i*[0 ones(1,n/2) -ones(1,n/2-1)];

h = ifft(sigma.*fft(f));
