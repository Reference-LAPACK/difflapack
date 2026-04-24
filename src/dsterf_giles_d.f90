!  DSTERF_D: Forward-mode differentiated DSTERF (eigenvalues only)
!
!  DSTERF computes all eigenvalues of a symmetric tridiagonal matrix.
!  This derivative routine internally computes eigenvectors (using DSTEQR)
!  to apply the Giles formula for eigenvalue derivatives.
!
!  =====================================================================
!  OPTIMIZATION: Uses DGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE DSTERF_D(n, d, dd, e, ed, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  INTEGER, INTENT(IN) :: n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: d(*), dd(*), e(*)
  DOUBLE PRECISION, INTENT(IN) :: ed(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

!     .. Local Scalars ..
  INTEGER :: i, j, info_internal

!     .. Local Arrays ..
  DOUBLE PRECISION, ALLOCATABLE :: d_copy(:), e_copy(:), z(:,:), work(:)
  DOUBLE PRECISION, ALLOCATABLE :: AB(:,:), Temp(:,:), VtTdV(:,:)

!     .. External Subroutines ..
  EXTERNAL :: DSTEQR, DGEMM, DGBMV

!     .. Executable Statements ..

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  ! Copy input and compute eigenvectors using DSTEQR
  ALLOCATE(d_copy(n), e_copy(max(1,n-1)), z(n, n), work(max(1, 2*n-2)))
  d_copy(1:n) = d(1:n)
  IF (n > 1) e_copy(1:n-1) = e(1:n-1)
  
  z = ZERO
  DO i = 1, n
    z(i, i) = ONE
  END DO
  
  CALL DSTEQR('V', n, d_copy, e_copy, z, n, work, info_internal)
  IF (info_internal /= 0) THEN
    info = info_internal
    DEALLOCATE(d_copy, e_copy, z, work)
    RETURN
  END IF

  ! Store dA in banded format
  ALLOCATE(AB(LDAB, n))
  AB = ZERO
  DO j = 1, n
    AB(2, j) = dd(j)
  END DO
  DO j = 2, n
    AB(1, j) = ed(j-1)
  END DO
  DO j = 1, n-1
    AB(3, j) = ed(j)
  END DO

  ! Compute Temp = dA * V using DGBMV
  ALLOCATE(Temp(n, n))
  DO j = 1, n
    CALL DGBMV('N', n, n, KL, KU, ONE, AB, LDAB, z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(n, n))
  CALL DGEMM('T', 'N', n, n, n, ONE, z, n, Temp, n, ZERO, VtTdV, n)

  ! Eigenvalue derivatives from diagonal
  DO i = 1, n
    dd(i) = VtTdV(i, i)
  END DO

  ! Copy eigenvalues to output
  d(1:n) = d_copy(1:n)
  info = 0

  DEALLOCATE(d_copy, e_copy, z, work, AB, Temp, VtTdV)

END SUBROUTINE DSTERF_D
