program test
use definitions,only:dp
use bdg_observables,only:bdg_phs_matrix_residual
implicit none
complex(dp)::h(4,4),bad(4,4)
h=0._dp;h(1,1)=1._dp;h(2,2)=2._dp;h(3,3)=-1._dp;h(4,4)=-2._dp
if(bdg_phs_matrix_residual(h,h)/=0._dp)error stop 'canonical PHS rejected'
bad=h;bad(1,1)=2._dp;bad(2,2)=1._dp
! Same +/- paired spectrum, but wrong canonical electron/hole correspondence.
if(bdg_phs_matrix_residual(bad,bad)<1._dp)error stop 'isospectral PHS violation missed'
print *, 'PASS paired eigenvalues do not replace matrix PHS'
end program
