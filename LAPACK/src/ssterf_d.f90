!  SSTERF_D: Forward-mode differentiated SSTERF (eigenvalues only)
!
!  SSTERF computes all eigenvalues of a symmetric tridiagonal matrix.
!  This derivative routine internally computes eigenvectors (using SSTEQR)
!  to apply the Giles formula for eigenvalue derivatives.
!
!  =====================================================================
!  OPTIMIZATION: Uses SGBMV for banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O(3N) = O(N) for banded dA (LDAB=3 rows × N cols)
!    - Memory savings: ~N²/3 for large N
!  =====================================================================
SUBROUTINE SSTERF_D(n, d, dd, e, ed, info)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  INTEGER, INTENT(IN) :: n
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: d(*), dd(*), e(*)
  REAL, INTENT(IN) :: ed(*)

!     .. Parameters ..
  INTEGER, PARAMETER :: KL = 1, KU = 1, LDAB = 3
  REAL, PARAMETER :: ONE = 1.0e0, ZERO = 0.0e0

!     .. Local Scalars ..
  INTEGER :: i, j, info_internal

!     .. Local Arrays ..
  REAL, ALLOCATABLE :: d_copy(:), e_copy(:), z(:,:), work(:)
  REAL, ALLOCATABLE :: AB(:,:), Temp(:,:), VtTdV(:,:)

!     .. External Subroutines ..
  EXTERNAL :: SSTEQR, SGEMM, SGBMV

!     .. Executable Statements ..

  IF (n <= 0) THEN
    info = 0
    RETURN
  END IF

  ! Copy input and compute eigenvectors using SSTEQR
  ALLOCATE(d_copy(n), e_copy(max(1,n-1)), z(n, n), work(max(1, 2*n-2)))
  d_copy(1:n) = d(1:n)
  IF (n > 1) e_copy(1:n-1) = e(1:n-1)
  
  z = ZERO
  DO i = 1, n
    z(i, i) = ONE
  END DO
  
  CALL SSTEQR('V', n, d_copy, e_copy, z, n, work, info_internal)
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

  ! Compute Temp = dA * V using SGBMV
  ALLOCATE(Temp(n, n))
  DO j = 1, n
    CALL SGBMV('N', n, n, KL, KU, ONE, AB, LDAB, z(1,j), 1, ZERO, Temp(1,j), 1)
  END DO

  ! Compute VtTdV = V^T * Temp
  ALLOCATE(VtTdV(n, n))
  CALL SGEMM('T', 'N', n, n, n, ONE, z, n, Temp, n, ZERO, VtTdV, n)

  ! Eigenvalue derivatives from diagonal
  DO i = 1, n
    dd(i) = VtTdV(i, i)
  END DO

  ! Copy eigenvalues to output
  d(1:n) = d_copy(1:n)
  info = 0

  DEALLOCATE(d_copy, e_copy, z, work, AB, Temp, VtTdV)

END SUBROUTINE SSTERF_D
