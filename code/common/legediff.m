function pout = legediff(pin)
% Legendre spectral differentiation 
% pin: coefficients of the Legendre expansion of the given function
% pout: coefficients of the Legendre expansion of its derivative
% Note that the derivative is with respect to the standard variable t in
% [-1,1].
  n=length(pin);
  pout=zeros(n,1);

  pk=pin(n);
  pkm1=pin(n-1);
  pkm2=0;

  for k=n:-1:2
    j=k-1;
    pout(k-1)=pk*(2*j-1);
    if k >= 3
      pkm2=pin(k-2)+pk;
    end
    pk=pkm1;
    pkm1=pkm2;
  end
