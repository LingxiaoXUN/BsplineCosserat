function vec=vector_inverse_tilde(skew)
vec = zeros(3,1);
vec(1) = skew(3,2);
vec(2) = skew(1,3);
vec(3) = skew(2,1);