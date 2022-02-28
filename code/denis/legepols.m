  function pols = legepols(x,n)
  % return values of legendre polynomial p_0(x), p_1(x), ..., p_n(x)
  m=length(x);
  pols=ones(m,n+1);

  if n == 0 
    return
  end

  pols(:,2)=x;

  for k=1:n-1
    pols(:,k+2)=( (2*k+1)*x.*pols(:,k+1) - k*pols(:,k) )/(k+1);
  end


