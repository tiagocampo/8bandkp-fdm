module partition_state_adapter
use definitions,only:dp
use,intrinsic::ieee_arithmetic,only:ieee_is_finite
implicit none
private
public::expand_partition_states
contains
subroutine expand_partition_states(phi,uq,coefficients,full,status)
! Caller supplies one consistent orthonormal [Phi,Uq] partition.
! Pure representation change; no normalization repair, density or unit conversion.
complex(dp),intent(in)::phi(:,:),uq(:,:),coefficients(:,:)
complex(dp),allocatable,intent(out)::full(:,:)
integer,intent(out)::status
complex(dp),allocatable::answer(:,:)
integer::m
status=1;m=size(phi,2)
if(size(phi,1)/=size(uq,1).or.size(coefficients,1)/=m+size(uq,2))return
if(.not.finite(phi).or..not.finite(uq).or..not.finite(coefficients))return
answer=matmul(phi,coefficients(1:m,:))+matmul(uq,coefficients(m+1:,:))
if(.not.finite(answer))return
call move_alloc(answer,full);status=0
end subroutine
logical function finite(a)
complex(dp),intent(in)::a(:,:)
finite=all(ieee_is_finite(real(a,dp))).and.all(ieee_is_finite(aimag(a)))
end function
end module
