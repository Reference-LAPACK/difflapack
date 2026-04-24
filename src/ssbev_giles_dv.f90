!  SSBEV_D: Forward-mode differentiated SSBEV (Single precision, Symmetric Banded)
!
!  =====================================================================
!  OPTIMIZATION: Uses SSBMV for symmetric banded matrix-vector multiply.
!
!  Instead of expanding the banded derivative matrix to a full N×N
!  dense matrix for SGEMM, this implementation uses SSBMV for the
!  dA * V multiplication step directly on the banded storage.
!
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE SSBEV_DV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
     work, workd, lwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  REAL, INTENT(INOUT) :: ab(ldab, n)
  REAL, INTENT(IN) :: abd(ndir, ldab, n)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV
  REAL, DIMENSION(:, :), ALLOCATABLE :: ab_save

!     .. External Subroutines ..
  EXTERNAL :: SSBEV, SGEMM, SSBMV, SHADAMARD, SLACPY

!     .. Executable Statements ..

  IF (lwork == -1) THEN
    work(1) = REAL(max(1, 3*n - 2))
    info = 0
    RETURN
  END IF

  ALLOCATE(ab_save(ldab, n))
  CALL SLACPY('A', ldab, n, ab, ldab, ab_save, ldab)
  DO idir = 1, ndir
    CALL SLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    CALL SSBEV_D(jobz, &
&     uplo, &
&     n, &
&     kd, &
&     ab, &
&     abd(idir, 1, 1), &
&     ldab, &
&     w, &
&     wd(idir, 1), &
&     z, &
&     zd(idir, 1, 1), &
&     ldz, &
&     work, &
&     workd(idir, 1), &
&     info)
  END DO
  DEALLOCATE(ab_save)

END SUBROUTINE SSBEV_DV
