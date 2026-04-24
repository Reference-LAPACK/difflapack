!  DSBEVD_D: Forward-mode differentiated DSBEVD (Symmetric Banded, Divide and Conquer)
!
!  =====================================================================
!  OPTIMIZATION: Uses DSBMV for symmetric banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE DSBEVD_DV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
     work, workd, lwork, iwork, liwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, liwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, n)
  DOUBLE PRECISION, INTENT(IN) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)
  INTEGER :: iwork(*)

!     .. Parameters ..
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV

!     .. External Subroutines ..
  EXTERNAL :: DSBEVD, DGEMM, DSBMV, DHADAMARD

!     .. Executable Statements ..

  block
    DOUBLE PRECISION :: ab0(ldab, n)
    ab0(1:ldab, 1:n) = ab(1:ldab, 1:n)
    IF (LWORK == -1 .OR. LIWORK == -1) THEN
      ab(1:ldab, 1:n) = ab0(1:ldab, 1:n)
      CALL DSBEVD_D(jobz, uplo, n, kd, ab, abd(1, 1, 1), ldab, &
                    w, wd(1, 1), z, zd(1, 1, 1), ldz, &
                    work, workd(1, 1), lwork, iwork, liwork, info)
      RETURN
    END IF
    DO idir = 1, ndir
      ab(1:ldab, 1:n) = ab0(1:ldab, 1:n)
      CALL DSBEVD_D(jobz, uplo, n, kd, ab, abd(idir, 1, 1), ldab, &
                    w, wd(idir, 1), z, zd(idir, 1, 1), ldz, &
                    work, workd(idir, 1), lwork, iwork, liwork, info)
      IF (INFO /= 0) RETURN
    END DO
  end block

END SUBROUTINE DSBEVD_DV
