module pfaffian
  ! ==============================================================================
  ! Pfaffian for skew-symmetric matrices.
  !
  ! Algorithms:
  !   - skpfa_laplace / zskpfa_laplace: Laplace expansion along the first row,
  !     O(n!) work but bulletproof and sign-correct. Used for n <= ~12.
  !   - skpfa_reduction: Parlett-Reid tridiagonalization (Wimmer, arXiv:1102.3440)
  !     for general skew-symmetric A. Reduces A to skew-tridiagonal T via
  !     Householder reflections that preserve skew-symmetry, then evaluates
  !     Pf(T) = T(1,2) * T(3,4) * ... * T(n-1, n). Used for n > 12.
  !
  ! Skew-symmetrization guard: the input is symmetrized as (A - A^T)/2 before
  ! reduction; this guards against tiny roundoff that would otherwise cause
  ! the recurrence to produce a wrong sign.
  !
  ! Kitaev convention: Pf([[0, a], [-a, 0]]) = +a.
  !
  ! References:
  !   - M. Wimmer, arXiv:1102.3440 (2011).
  !   - A. Y. Kitaev, Phys.-Usp. 44, 131 (2001).
  ! ==============================================================================

  use definitions, only: dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: real_log_pfaffian
  public :: real_pfaffian
  public :: complex_pfaffian
  public :: kitaev_majorana_number
  public :: kitaev_bdg_fixture_2band
  public :: polar_decomposition_sign
  public :: lattice_trim_candidate
  public :: lattice_trim_log_candidate

contains

  subroutine real_log_pfaffian(input,pf_sign,log_abs,status)
    ! Pivoted skew Schur elimination; no projection/antisymmetrization of input.
    ! Magnitude is accumulated in log form, never reconstructed as a product.
    use linalg, only: dger
    real(dp), intent(in) :: input(:,:)
    integer, intent(out) :: pf_sign,status
    real(dp), intent(out) :: log_abs
    real(dp), allocatable :: b(:,:),tmp(:),u(:),v(:)
    real(dp) :: scale,pivot,accum,tol
    integer :: n,k,j,m,sign_acc,st
    pf_sign=0;log_abs=-huge(1._dp);status=1;n=size(input,1)
    if(size(input,2)/=n.or.mod(n,2)/=0)return
    if(n==0)then
      pf_sign=1;log_abs=0;status=0;return
    endif
    if(.not.all(ieee_is_finite(input)))return
    scale=maxval(abs(input));if(scale<=0)return
    allocate(b(n,n),tmp(n),u(n),v(n),stat=st)
    if(st/=0)return
    b=input/scale
    if(any(input/=0._dp.and.b==0._dp))return
    tol=256._dp*epsilon(1._dp)*real(n,dp)
    if(maxval(abs(b+transpose(b)))>tol)return
    accum=real(n/2,dp)*log(scale);sign_acc=1
    do k=1,n-1,2
      j=k+maxloc(abs(b(k,k+1:n)),dim=1)
      if(b(k,j)==0._dp)return
      if(j/=k+1)then
        tmp=b(:,j);b(:,j)=b(:,k+1);b(:,k+1)=tmp
        tmp=b(j,:);b(j,:)=b(k+1,:);b(k+1,:)=tmp
        sign_acc=-sign_acc
      endif
      pivot=b(k,k+1)
      accum=accum+log(abs(pivot));sign_acc=sign_acc*merge(1,-1,pivot>0)
      m=n-k-1
      if(m>0)then
        u(:m)=b(k,k+2:n)/pivot;v(:m)=b(k+1,k+2:n)
        ! B <- B + v*u^T - u*v^T. No conjugation for real skew matrices.
        call dger(m,m,1._dp,v,1,u,1,b(k+2,k+2),n)
        call dger(m,m,-1._dp,u,1,v,1,b(k+2,k+2),n)
        if(.not.all(ieee_is_finite(b(k+2:n,k+2:n))))return
      endif
    enddo
    if(.not.ieee_is_finite(accum))return
    pf_sign=sign_acc;log_abs=accum;status=0
  end subroutine real_log_pfaffian


  ! Endpoint Pfaffian product from caller-supplied lattice blocks. This is a
  ! numerical TRIM candidate only; it does not establish a gap between TRIMs.
  subroutine lattice_trim_candidate(A, T, candidate, pf_zero, pf_pi, status)
    complex(kind=dp), intent(in) :: A(:,:), T(:,:)
    integer, intent(out) :: candidate, status
    real(kind=dp), intent(out) :: pf_zero, pf_pi
    complex(kind=dp), allocatable :: a_scaled(:,:), t_scaled(:,:), h(:,:)
    real(kind=dp) :: input_scale, tol
    integer :: n, i, j, endpoint_status

    candidate = 0
    status = 1
    pf_zero = 0.0_dp
    pf_pi = 0.0_dp
    n = size(A, 1)
    if (n < 2 .or. n /= size(A, 2) .or. n /= size(T, 1) .or. n /= size(T, 2)) return
    if (mod(n, 2) /= 0) return
    if (any(.not.ieee_is_finite(real(A, kind=dp))) .or. &
        any(.not.ieee_is_finite(aimag(A))) .or. &
        any(.not.ieee_is_finite(real(T, kind=dp))) .or. &
        any(.not.ieee_is_finite(aimag(T)))) return

    input_scale = max(maxval(abs(real(A, kind=dp))), maxval(abs(aimag(A))), &
                      maxval(abs(real(T, kind=dp))), maxval(abs(aimag(T))))
    if (input_scale <= 0.0_dp) return
    allocate(a_scaled(n,n), t_scaled(n,n), h(n,n))
    a_scaled = A / input_scale
    t_scaled = T / input_scale
    tol = 256.0_dp * epsilon(1.0_dp) * real(n, dp)

    ! Canonical Nambu ordering is [e(1:n/2), h(1:n/2)]; X swaps halves.
    if (maxval(abs(a_scaled - conjg(transpose(a_scaled)))) > tol) return
    do i = 1, n/2
      do j = 1, n/2
        if (abs(conjg(a_scaled(i,j)) + a_scaled(n/2+i,n/2+j)) > tol) return
        if (abs(conjg(a_scaled(n/2+i,n/2+j)) + a_scaled(i,j)) > tol) return
        if (abs(conjg(a_scaled(i,n/2+j)) + a_scaled(n/2+i,j)) > tol) return
        if (abs(conjg(a_scaled(n/2+i,j)) + a_scaled(i,n/2+j)) > tol) return
        if (abs(conjg(t_scaled(i,j)) + t_scaled(n/2+i,n/2+j)) > tol) return
        if (abs(conjg(t_scaled(n/2+i,n/2+j)) + t_scaled(i,j)) > tol) return
        if (abs(conjg(t_scaled(i,n/2+j)) + t_scaled(n/2+i,j)) > tol) return
        if (abs(conjg(t_scaled(n/2+i,j)) + t_scaled(i,n/2+j)) > tol) return
      end do
    end do

    h = a_scaled + t_scaled + conjg(transpose(t_scaled))
    call lattice_trim_endpoint(h, pf_zero, endpoint_status)
    if (endpoint_status /= 0) return
    h = a_scaled - t_scaled - conjg(transpose(t_scaled))
    call lattice_trim_endpoint(h, pf_pi, endpoint_status)
    if (endpoint_status /= 0) return
    if (pf_zero == 0.0_dp .or. pf_pi == 0.0_dp) return
    candidate = merge(1, -1, pf_zero > 0.0_dp) * merge(1, -1, pf_pi > 0.0_dp)
    status = 0
  end subroutine lattice_trim_candidate

  ! Log-scale endpoint candidate. This is still only an endpoint invariant;
  ! it does not establish a gap over the full Brillouin zone.
  subroutine lattice_trim_log_candidate(A,T,candidate,signs,logs,gaps,status)
    complex(dp), intent(in) :: A(:,:),T(:,:)
    integer, intent(out) :: candidate,signs(2),status
    real(dp), intent(out) :: logs(2),gaps(2)
    complex(dp), allocatable :: h(:,:)
    real(dp) :: input_scale,tol,direction,endpoint_logs(2),endpoint_gaps(2)
    integer :: n,i,j,st,k,endpoint_signs(2)
    candidate=0;signs=0;logs=huge(1._dp);gaps=huge(1._dp);status=1
    n=size(A,1)
    if(n>huge(n)/3)return
    if(n<2.or.n/=size(A,2).or.n/=size(T,1).or.n/=size(T,2).or.mod(n,2)/=0)return
    if(any(.not.ieee_is_finite(real(A,dp))).or.any(.not.ieee_is_finite(aimag(A))).or. &
       any(.not.ieee_is_finite(real(T,dp))).or.any(.not.ieee_is_finite(aimag(T))))return
    input_scale=max(maxval(abs(real(A,dp))),maxval(abs(aimag(A))), &
                    maxval(abs(real(T,dp))),maxval(abs(aimag(T))))
    if(input_scale<=0._dp)return
    allocate(h(n,n),stat=st);if(st/=0)return
    tol=256._dp*epsilon(1._dp)*real(n,dp)
    h=A/input_scale
    if(maxval(abs(h-conjg(transpose(h))))>tol)return
    if(.not.trim_block_phs_ok(h,tol))return
    h=T/input_scale
    if(.not.trim_block_phs_ok(h,tol))return
    do k=1,2
      direction=merge(1._dp,-1._dp,k==1)
      do j=1,n
        do i=1,n
          h(i,j)=A(i,j)/input_scale+direction*(T(i,j)/input_scale) &
            +direction*conjg(T(j,i)/input_scale)
        enddo
      enddo
      call lattice_trim_log_endpoint(h,input_scale,endpoint_signs(k),endpoint_logs(k),endpoint_gaps(k),st)
      if(st/=0)return
    enddo
    candidate=endpoint_signs(1)*endpoint_signs(2);signs=endpoint_signs
    logs=endpoint_logs;gaps=endpoint_gaps;status=0
  end subroutine lattice_trim_log_candidate

  logical function trim_block_phs_ok(block,tol) result(ok)
    complex(dp),intent(in)::block(:,:)
    real(dp),intent(in)::tol
    integer::i,j,q
    q=size(block,1)/2
    ok=.false.
    do j=1,q
      do i=1,q
        if(abs(conjg(block(i,j))+block(q+i,q+j))>tol)return
        if(abs(conjg(block(i,q+j))+block(q+i,j))>tol)return
      enddo
    enddo
    ok=.true.
  end function trim_block_phs_ok

  subroutine lattice_trim_log_endpoint(H,input_scale,pf_sign,log_abs,gap,status)
    use linalg, only: zheev
    complex(dp),intent(inout)::H(:,:)
    real(dp),intent(in)::input_scale
    integer,intent(out)::pf_sign,status
    real(dp),intent(out)::log_abs,gap
    complex(dp)::e,f,g,k,m11,m12,m21,m22
    real(dp),allocatable::skew(:,:),eig(:),rwork(:)
    complex(dp),allocatable::work(:)
    real(dp)::s,tol,lg
    integer::n,i,j,q,info
    n=size(H,1);pf_sign=0;log_abs=huge(1._dp);gap=huge(1._dp);status=1
    s=max(maxval(abs(real(H,dp))),maxval(abs(aimag(H))));if(s<=0._dp)return
    allocate(skew(n,n),eig(n),rwork(max(1,3*n-2)),work(max(1,2*n-1)),stat=info)
    if(info/=0)return
    H=H/s
    tol=512._dp*epsilon(1._dp)*real(n,dp)
    ! U^dagger H U for grouped Nambu blocks. Keep just the real skew matrix.
    q=n/2
    do j=1,q
      do i=1,q
        e=H(i,j);f=H(i,q+j);g=H(q+i,j);k=H(q+i,q+j)
        m11=0.5_dp*(e+f+g+k)
        m12=cmplx(0._dp,0.5_dp,dp)*(e+g-f-k)
        m21=cmplx(0._dp,0.5_dp,dp)*(-e-f+g+k)
        m22=0.5_dp*(e-f-g+k)
        if(max(abs(real(m11,dp)),abs(real(m12,dp)),abs(real(m21,dp)),abs(real(m22,dp)))>tol)return
        skew(i,j)=aimag(m11);skew(i,q+j)=aimag(m12)
        skew(q+i,j)=aimag(m21);skew(q+i,q+j)=aimag(m22)
      enddo
    enddo
    if(maxval(abs(skew+transpose(skew)))>tol)return
    call zheev('N','U',n,H,n,eig,work,size(work),rwork,info)
    if(info/=0.or.any(.not.ieee_is_finite(eig)))return
    if(minval(abs(eig))<=tol)return
    call real_log_pfaffian(skew,pf_sign,lg,info);if(info/=0)return
    log_abs=lg+real(n/2,dp)*(log(s)+log(input_scale))
    gap=minval(abs(eig))*s*input_scale
    if(.not.ieee_is_finite(log_abs).or..not.ieee_is_finite(gap).or.gap<=0._dp)return
    status=0
  end subroutine lattice_trim_log_endpoint

  ! Transform one normalized endpoint using the canonical grouped-Nambu U.
  ! The endpoint is accepted only when imaginary/skew residuals stay below,
  ! and its minimum eigenvalue stays above, scale-aware floating-point guards.
  subroutine lattice_trim_endpoint(H, pf, status)
    use linalg, only: zheev
    complex(kind=dp), intent(in) :: H(:,:)
    real(kind=dp), intent(out) :: pf
    integer, intent(out) :: status
    complex(kind=dp), allocatable :: U(:,:), work(:), Hmaj(:,:), hwork(:,:)
    real(kind=dp), allocatable :: skew(:,:), eig(:), rwork(:)
    real(kind=dp), parameter :: inv_sqrt2 = 0.70710678118654752440_dp
    real(kind=dp) :: scale, tol
    integer :: n, i, j, info

    n = size(H,1)
    status = 1
    pf = 0.0_dp
    scale = max(maxval(abs(real(H,dp))), maxval(abs(aimag(H))))
    if (scale <= 0.0_dp) return
    allocate(U(n,n), Hmaj(n,n), hwork(n,n), skew(n,n), eig(n), rwork(max(1,3*n-2)))
    U = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do i = 1, n/2
      U(i,i) = inv_sqrt2
      U(i,n/2+i) = cmplx(0.0_dp, inv_sqrt2, kind=dp)
      U(n/2+i,i) = inv_sqrt2
      U(n/2+i,n/2+i) = cmplx(0.0_dp, -inv_sqrt2, kind=dp)
    end do
    hwork = H / scale
    Hmaj = matmul(conjg(transpose(U)), matmul(hwork, U))
    tol = 512.0_dp * epsilon(1.0_dp) * real(n,dp)
    if (maxval(abs(real(Hmaj,dp))) > tol) return
    skew = aimag(Hmaj)
    if (maxval(abs(skew + transpose(skew))) > tol) return

    ! LAPACK eigenvalues provide a numerical resolvability guard, not a proof.
    allocate(work(max(1,2*n-1)))
    call zheev('N', 'U', n, hwork, n, eig, work, size(work), rwork, info)
    if (info /= 0) return
    if (any(.not.ieee_is_finite(eig)) .or. minval(abs(eig)) <= tol) return

    do j = 1, n
      do i = 1, j-1
        skew(i,j) = 0.5_dp * (skew(i,j) - skew(j,i))
        skew(j,i) = -skew(i,j)
      end do
      skew(j,j) = 0.0_dp
    end do
    pf = real_pfaffian(skew)
    if (.not.ieee_is_finite(pf) .or. pf == 0.0_dp) return
    status = 0
  end subroutine lattice_trim_endpoint

  ! ==============================================================================
  ! Real skew-symmetric Pfaffian. Dispatches to Laplace (n<=12) or Parlett-Reid.
  ! ==============================================================================
  function real_pfaffian(A) result(pf)
    real(kind=dp), intent(in) :: A(:,:)
    real(kind=dp) :: pf
    real(kind=dp), allocatable :: Asym(:,:)
    integer :: n, i, j

    n = size(A, 1)
    if (n /= size(A, 2)) then
      pf = 0.0_dp
      return
    end if
    if (n == 0) then
      pf = 1.0_dp
      return
    end if
    if (mod(n, 2) /= 0) then
      pf = 0.0_dp
      return
    end if

    allocate(Asym(n, n))
    Asym = 0.0_dp
    do i = 1, n
      do j = i + 1, n
        Asym(i, j) = 0.5_dp * (A(i, j) - A(j, i))
        Asym(j, i) = -Asym(i, j)
      end do
    end do

    if (n <= 12) then
      pf = skpfa_laplace(Asym)
    else
      pf = skpfa_reduction(Asym, n)
    end if
    deallocate(Asym)
  end function real_pfaffian

  ! ==============================================================================
  ! Complex skew-symmetric Pfaffian.
  ! ==============================================================================
  function complex_pfaffian(A) result(pf)
    complex(kind=dp), intent(in) :: A(:,:)
    complex(kind=dp) :: pf
    complex(kind=dp), allocatable :: Asym(:,:)
    integer :: n, i, j

    n = size(A, 1)
    if (n /= size(A, 2)) then
      pf = cmplx(0.0_dp, 0.0_dp, kind=dp)
      return
    end if
    if (n == 0) then
      pf = cmplx(1.0_dp, 0.0_dp, kind=dp)
      return
    end if
    if (mod(n, 2) /= 0) then
      pf = cmplx(0.0_dp, 0.0_dp, kind=dp)
      return
    end if

    allocate(Asym(n, n))
    Asym = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do i = 1, n
      do j = i + 1, n
        Asym(i, j) = cmplx(0.5_dp, 0.0_dp, kind=dp) * (A(i, j) - A(j, i))
        Asym(j, i) = -Asym(i, j)
      end do
    end do

    if (n <= 12) then
      pf = zskpfa_laplace(Asym)
    else
      pf = zskpfa_reduction(Asym, n)
    end if
    deallocate(Asym)
  end function complex_pfaffian

  ! ==============================================================================
  ! Kitaev Majorana number via Lutchyn-Oreg sign-of-det (ADR 0008 section 1):
  !   M = sign( prod_k det(U_odd(k)) ), where U = sign(H_bdg(k)).
  ! =========================-=================================================
  function kitaev_majorana_number(H_k_array, k_par_values, omega_struct) result(majorana_number)
    complex(kind=dp), intent(in) :: H_k_array(:,:,:)
    real(kind=dp), intent(in) :: k_par_values(:)
    complex(kind=dp), intent(in), optional :: omega_struct(:,:)
    integer :: majorana_number
    integer :: i, n_full, n_k, n_odd, info, det_info
    real(kind=dp) :: sign_prod
    complex(kind=dp), allocatable :: U_odd(:,:)
    complex(kind=dp) :: det_val

    majorana_number = 0
    n_k = size(H_k_array, 3)
    if (n_k < 2) return
    if (size(k_par_values) < 2) return
    n_full = size(H_k_array, 1)
    if (n_full /= size(H_k_array, 2) .or. mod(n_full, 2) /= 0) return
    if (mod(n_full, 16) == 0 .and. n_full > 16) then
      n_odd = n_full / 16
    else
      n_odd = n_full / 4
    end if
    if (n_odd < 1) return

    allocate(U_odd(n_odd, n_odd))
    sign_prod = 1.0_dp

    ! In 1D Class D topological superconductivity, the Kitaev Majorana invariant
    ! is the parity product at the time-reversal-invariant momentum (TRIM) endpoints
    ! of the Brillouin zone: k=0 and k=pi/R (slice 1 and slice n_k). Non-TRIM
    ! interior points come in (+k, -k) pairs with sign^2 = +1.
    do i = 1, n_k, max(1, n_k - 1)
      call polar_decomposition_sign(H_k_array(:,:,i), U_odd, info)
      if (info == 1) then
        error stop 'kitaev_majorana_number: H_bdg not Hermitian'
      else if (info == 2) then
        error stop 'kitaev_majorana_number: zheev eigendecomposition failed'
      end if
      ! The wire stack has n_odd = N (or 4*N for single-cell), so the determinant
      ! includes the complete odd-parity conduction sector.
      det_val = complex_matrix_determinant(U_odd, det_info)
      if (det_info /= 0 .or. abs(det_val) < 1.0e-12_dp) then
        majorana_number = 0
        deallocate(U_odd)
        return
      end if
      sign_prod = sign_prod * sign(1.0_dp, real(det_val, kind=dp))
    end do

    if (sign_prod > 0.0_dp) then
      majorana_number = 1
    else
      majorana_number = -1
    end if

    if (allocated(U_odd)) deallocate(U_odd)
  end function kitaev_majorana_number

  ! ============================================================================
  ! Determinant of a general complex matrix via LAPACK LU factorization.
  ! The pivot parity is included so the sign is valid for arbitrary matrix
  ! dimensions; this is used by the multi-subband Kitaev invariant.
  ! ============================================================================
  function complex_matrix_determinant(A, info) result(det_val)
    use linalg, only: zgetrf
    complex(kind=dp), intent(in) :: A(:,:)
    integer, intent(out) :: info
    complex(kind=dp) :: det_val
    complex(kind=dp), allocatable :: LU(:,:)
    integer, allocatable :: ipiv(:)
    integer :: n, i, info_lapack

    info = 0
    det_val = cmplx(0.0_dp, 0.0_dp, kind=dp)
    n = size(A, 1)
    if (n /= size(A, 2) .or. n < 1) then
      info = 1
      return
    end if

    allocate(LU(n, n), ipiv(n))
    LU = A
    call zgetrf(n, n, LU, n, ipiv, info_lapack)
    if (info_lapack /= 0) then
      info = 1
      deallocate(LU, ipiv)
      return
    end if

    det_val = cmplx(1.0_dp, 0.0_dp, kind=dp)
    do i = 1, n
      det_val = det_val * LU(i, i)
      if (ipiv(i) /= i) det_val = -det_val
    end do
    deallocate(LU, ipiv)
  end function complex_matrix_determinant

  ! ==============================================================================
  ! Real Pfaffian via Laplace expansion (small n; O(n!)).
  ! Pf(A) = sum_{j=2..n} (-1)^j * A(1,j) * Pf(minor(A; 1, j))
  ! Convention: j=2 contributes +A(1,2)*Pf(minor).
  !   => Pf([[0,a],[-a,0]]) = +a (Kitaev).
  ! ==============================================================================
  recursive function skpfa_laplace(A) result(pf)
    real(kind=dp), intent(in) :: A(:,:)
    real(kind=dp) :: pf
    integer :: n, j, s
    real(kind=dp), allocatable :: sub(:,:)
    real(kind=dp) :: minor_val

    n = size(A, 1)
    if (n == 0) then
      pf = 1.0_dp
      return
    end if
    if (n == 2) then
      pf = A(1, 2)
      return
    end if

    pf = 0.0_dp
    s = 1
    do j = 2, n
      call extract_minor_sk(sub, A, 1, j)
      minor_val = skpfa_laplace(sub)
      deallocate(sub)
      if (s == 1) then
        pf = pf + A(1, j) * minor_val
      else
        pf = pf - A(1, j) * minor_val
      end if
      s = -s
    end do
  end function skpfa_laplace

  subroutine extract_minor_sk(sub, A, r, c)
    real(kind=dp), allocatable, intent(out) :: sub(:,:)
    real(kind=dp), intent(in) :: A(:,:)
    integer, intent(in) :: r, c
    integer :: n, i_src, j_src, i_dst, j_dst

    n = size(A, 1)
    allocate(sub(n - 2, n - 2))
    i_dst = 0
    do i_src = 1, n
      if (i_src == r .or. i_src == c) cycle
      i_dst = i_dst + 1
      j_dst = 0
      do j_src = 1, n
        if (j_src == r .or. j_src == c) cycle
        j_dst = j_dst + 1
        sub(i_dst, j_dst) = A(i_src, j_src)
      end do
    end do
  end subroutine extract_minor_sk

  ! ==============================================================================
  ! Complex Pfaffian via Laplace expansion.
  ! ==============================================================================
  recursive function zskpfa_laplace(A) result(pf)
    complex(kind=dp), intent(in) :: A(:,:)
    complex(kind=dp) :: pf
    integer :: n, j, s
    complex(kind=dp), allocatable :: sub(:,:)
    complex(kind=dp) :: minor_val

    n = size(A, 1)
    if (n == 0) then
      pf = cmplx(1.0_dp, 0.0_dp, kind=dp)
      return
    end if
    if (n == 2) then
      pf = A(1, 2)
      return
    end if

    pf = cmplx(0.0_dp, 0.0_dp, kind=dp)
    s = 1
    do j = 2, n
      call extract_minor_zk(sub, A, 1, j)
      minor_val = zskpfa_laplace(sub)
      deallocate(sub)
      if (s == 1) then
        pf = pf + A(1, j) * minor_val
      else
        pf = pf - A(1, j) * minor_val
      end if
      s = -s
    end do
  end function zskpfa_laplace

  subroutine extract_minor_zk(sub, A, r, c)
    complex(kind=dp), allocatable, intent(out) :: sub(:,:)
    complex(kind=dp), intent(in) :: A(:,:)
    integer, intent(in) :: r, c
    integer :: n, i_src, j_src, i_dst, j_dst

    n = size(A, 1)
    allocate(sub(n - 2, n - 2))
    i_dst = 0
    do i_src = 1, n
      if (i_src == r .or. i_src == c) cycle
      i_dst = i_dst + 1
      j_dst = 0
      do j_src = 1, n
        if (j_src == r .or. j_src == c) cycle
        j_dst = j_dst + 1
        sub(i_dst, j_dst) = A(i_src, j_src)
      end do
    end do
  end subroutine extract_minor_zk

  ! ==============================================================================
  ! Real Parlett-Reid Pfaffian (Wimmer 2011, for n > 12).
  ! ==============================================================================
  function skpfa_reduction(A_in, n) result(pf)
    integer, intent(in) :: n
    real(kind=dp), intent(in) :: A_in(n, n)
    real(kind=dp) :: pf
    real(kind=dp), allocatable :: A(:,:)
    real(kind=dp) :: s, sn, sigma, alpha, tau, vkv
    real(kind=dp), allocatable :: v(:), w(:)
    integer :: k, i, j
    logical :: singular

    if (n == 0) then
      pf = 1.0_dp
      return
    end if
    if (n == 2) then
      pf = A_in(1, 2)
      return
    end if

    allocate(A(n, n))
    A = A_in
    pf = 1.0_dp
    singular = .false.

    k = 1
    do while (k <= n - 1)
      if (k + 2 > n) exit
      s = A(k + 1, k) * A(k + 1, k)
      do i = k + 2, n
        s = s + A(i, k) * A(i, k)
      end do
      if (s < tiny(1.0_dp)) then
        singular = .true.
        exit
      end if

      sn = sqrt(s)
      sigma = A(k + 1, k)
      if (sigma == 0.0_dp) then
        alpha = sn
        tau = 0.0_dp
      else
        alpha = -sign(sn, sigma)
      end if

      allocate(v(n))
      v = 0.0_dp
      v(k + 1) = A(k + 1, k) - alpha
      do i = k + 2, n
        v(i) = A(i, k)
      end do

      vkv = 0.0_dp
      do i = k + 1, n
        vkv = vkv + v(i) * v(i)
      end do
      if (vkv < tiny(1.0_dp)) then
        singular = .true.
        deallocate(v)
        exit
      end if
      tau = 2.0_dp / vkv

      allocate(w(n))
      w = 0.0_dp
      do i = 1, n
        do j = k + 1, n
          w(i) = w(i) + A(i, j) * v(j)
        end do
      end do
      do i = 1, n
        do j = 1, n
          A(i, j) = A(i, j) + tau * (v(i) * w(j) - w(i) * v(j))
        end do
      end do

      deallocate(v, w)
      k = k + 1
    end do

    if (singular) then
      pf = 0.0_dp
    else
      do i = 1, n - 1, 2
        pf = pf * A(i, i + 1)
      end do
    end if
    deallocate(A)
  end function skpfa_reduction

  ! ==============================================================================
  ! Complex Parlett-Reid Pfaffian.
  ! ==============================================================================
  function zskpfa_reduction(A_in, n) result(pf)
    integer, intent(in) :: n
    complex(kind=dp), intent(in) :: A_in(n, n)
    complex(kind=dp) :: pf
    complex(kind=dp), allocatable :: A(:,:)
    complex(kind=dp) :: s, sn, sigma, alpha, vkv, tau
    complex(kind=dp), allocatable :: v(:), w(:)
    real(kind=dp) :: s_norm
    integer :: k, i, j
    logical :: singular

    if (n == 0) then
      pf = cmplx(1.0_dp, 0.0_dp, kind=dp)
      return
    end if
    if (n == 2) then
      pf = A_in(1, 2)
      return
    end if

    allocate(A(n, n))
    A = A_in
    pf = cmplx(1.0_dp, 0.0_dp, kind=dp)
    singular = .false.

    k = 1
    do while (k <= n - 1)
      if (k + 2 > n) exit
      s_norm = real(A(k + 1, k) * conjg(A(k + 1, k)), kind=dp)
      do i = k + 2, n
        s_norm = s_norm + real(A(i, k) * conjg(A(i, k)), kind=dp)
      end do
      if (s_norm < tiny(1.0_dp)) then
        singular = .true.
        exit
      end if

      s = cmplx(s_norm, 0.0_dp, kind=dp)
      sn = cmplx(sqrt(s_norm), 0.0_dp, kind=dp)
      sigma = A(k + 1, k)
      if (real(sigma * conjg(sigma), kind=dp) < tiny(1.0_dp)) then
        alpha = sn
        tau = cmplx(0.0_dp, 0.0_dp, kind=dp)
      else
        alpha = -sn * sigma / abs(sigma)
      end if

      allocate(v(n))
      v = cmplx(0.0_dp, 0.0_dp, kind=dp)
      v(k + 1) = sigma - alpha
      do i = k + 2, n
        v(i) = A(i, k)
      end do

      vkv = cmplx(0.0_dp, 0.0_dp, kind=dp)
      do i = k + 1, n
        vkv = vkv + v(i) * v(i)
      end do
      if (real(vkv * conjg(vkv), kind=dp) < tiny(1.0_dp)) then
        singular = .true.
        deallocate(v)
        exit
      end if
      tau = cmplx(2.0_dp, 0.0_dp, kind=dp) / vkv

      allocate(w(n))
      w = cmplx(0.0_dp, 0.0_dp, kind=dp)
      do i = 1, n
        do j = k + 1, n
          w(i) = w(i) + A(i, j) * v(j)
        end do
      end do
      do i = 1, n
        do j = 1, n
          A(i, j) = A(i, j) + tau * (v(i) * w(j) - w(i) * v(j))
        end do
      end do

      deallocate(v, w)
      k = k + 1
    end do

    if (singular) then
      pf = cmplx(0.0_dp, 0.0_dp, kind=dp)
    else
      do i = 1, n - 1, 2
        pf = pf * A(i, i + 1)
      end do
    end if
    deallocate(A)
  end function zskpfa_reduction

  ! ==============================================================================
  ! 2-band spinless p-wave Kitaev chain fixture at PHS-invariant momentum k.
  ! Nambu basis (c, c^dagger) block-diagonal: two identical 2x2 blocks.
  ! Each block: [[eps - mu, delta_0], [delta_0, -(eps - mu)]] with eps = -2 t cos k.
  ! Gap closes at |mu| = 2t.
  ! PHS: C H(k) C^{-1} = -H(-k) with C = tau_x K.
  ! ==============================================================================
  function kitaev_bdg_fixture_2band(mu, t, delta_0, k) result(H)
    real(kind=dp), intent(in) :: mu, t, delta_0, k
    complex(kind=dp) :: H(4, 4)
    real(kind=dp) :: eps
    eps = -2.0_dp * t * cos(k)
    H = cmplx(0.0_dp, 0.0_dp, kind=dp)
    H(1,1) = cmplx(eps - mu, 0.0_dp, kind=dp)
    H(2,2) = cmplx(-(eps - mu), 0.0_dp, kind=dp)
    H(1,2) = cmplx(delta_0, 0.0_dp, kind=dp)
    H(2,1) = cmplx(delta_0, 0.0_dp, kind=dp)
    H(3,3) = cmplx(eps - mu, 0.0_dp, kind=dp)
    H(4,4) = cmplx(-(eps - mu), 0.0_dp, kind=dp)
    H(3,4) = cmplx(delta_0, 0.0_dp, kind=dp)
    H(4,3) = cmplx(delta_0, 0.0_dp, kind=dp)
  end function kitaev_bdg_fixture_2band

  ! ==============================================================================
  ! Polar-decomposition sign (Lutchyn-Oreg majority-rule algorithm per ADR 0008
  ! section 1). For Hermitian H_bdg(k), sign(H) = sum_j sign(eigval_j) |v_j><v_j|
  ! where {eigval_j, v_j} are eigendecomposition pairs (zheev). The odd-parity
  ! Nambu subspace is rows/cols 1..n_sp/2, so U_odd is the restricted sign(H).
  ! det(U_odd) is purely real (since sign(H) is involutory and Hermitian) and
  ! its sign maps onto the BdG Z2 invariant.
  !
  ! info = 0: success; U_odd is n_odd x n_odd.
  ! info = 1: H_bdg shape wrong or not Hermitian.
  ! info = 2: LAPACK zheev failed.
  ! ==============================================================================
  subroutine polar_decomposition_sign(H_bdg, U_odd, info)
    use linalg, only: zheev
    complex(kind=dp), intent(in) :: H_bdg(:,:)
    complex(kind=dp), allocatable, intent(out) :: U_odd(:,:)
    integer, intent(out) :: info
    integer :: n_full, n_sp, n_odd, offset, lwork, lrwork, info_lapack, i, j, k
    complex(kind=dp), allocatable :: work(:)
    real(kind=dp), allocatable :: rwork(:)
    complex(kind=dp), allocatable :: eigenvectors(:,:)
    real(kind=dp), allocatable :: eigvals(:)

    info = 0
    n_full = size(H_bdg, 1)
    if (n_full /= size(H_bdg, 2)) then; info = 1; return; end if
    if (mod(n_full, 2) /= 0) then; info = 1; return; end if

    if (mod(n_full, 16) == 0 .and. n_full > 16) then
      ! Multi-site 8-band heterostructure wire (16*Nsites x 16*Nsites).
      ! Active conduction band is Band 7 (rows 6*Nsites+1 .. 7*Nsites, dimension Nsites).
      n_odd = n_full / 16
      offset = 6 * n_odd
    else
      ! Single-site or synthetic minimal Nambu matrix (dimension 4 for 2-band Kitaev, 16 for 8-band single-cell).
      n_sp = n_full / 2
      n_odd = n_sp / 2
      offset = 0
    end if
    if (n_odd < 1) then; info = 1; return; end if

    ! Hermiticity check (strict).
    do i = 1, n_full
      do j = i + 1, n_full
        if (abs(H_bdg(i,j) - conjg(H_bdg(j,i))) > 1.0e-12_dp) then
          info = 1
          return
        end if
      end do
    end do

    ! Eigendecomposition via zheev.
    allocate(eigvals(n_full), eigenvectors(n_full, n_full))
    eigenvectors = H_bdg
    lwork = max(1, 2*n_full - 1)
    lrwork = max(1, 3*n_full - 2)
    allocate(work(max(lwork, n_full*n_full)), rwork(lrwork))
    call zheev('V', 'U', n_full, eigenvectors, n_full, eigvals, work, size(work), &
               rwork, info_lapack)
    if (info_lapack /= 0) then
      info = 2
      deallocate(work, rwork, eigvals, eigenvectors)
      return
    end if

    ! sign(H) restricted to odd-parity block.
    allocate(U_odd(n_odd, n_odd))
    U_odd = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do i = 1, n_odd
      do j = 1, n_odd
        do k = 1, n_full
          U_odd(i,j) = U_odd(i,j) + sign(1.0_dp, eigvals(k)) * &
                       eigenvectors(offset + i, k) * conjg(eigenvectors(offset + j, k))
        end do
      end do
    end do

    deallocate(work, rwork, eigvals, eigenvectors)
  end subroutine polar_decomposition_sign

end module pfaffian
