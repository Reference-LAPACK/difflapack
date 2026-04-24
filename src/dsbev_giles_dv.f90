!  DSBEV_D: Forward-mode differentiated DSBEV (Symmetric Banded storage)
!
!  Computes eigenvalues, eigenvectors, and their derivatives for a
!  real symmetric banded matrix using the Giles formula.
!
!  =====================================================================
!  OPTIMIZATION: Uses DSBMV for symmetric banded matrix-vector multiply.
!
!  Instead of expanding the banded derivative matrix to a full N×N
!  dense matrix for DGEMM, this implementation uses DSBMV for the
!  dA * V multiplication step directly on the banded storage.
!
!  Band storage format:
!  For UPLO='U': AB(kd+1+i-j, j) = A(i,j) for max(1,j-kd)<=i<=j
!  For UPLO='L': AB(1+i-j, j) = A(i,j) for j<=i<=min(n,j+kd)
!
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE DSBEV_DV(jobz, uplo, n, kd, ab, abd, ldab, w, wd, z, zd, ldz, &
     work, workd, lwork, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, uplo
  INTEGER, INTENT(IN) :: kd, ldab, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info

!     .. Array Arguments ..
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, n)
  DOUBLE PRECISION, INTENT(IN) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

!     .. Parameters ..
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: Temp, Fmat, VtTdV, FVtTdV
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ab_save

!     .. External Subroutines ..
  EXTERNAL :: DSBEV, DGEMM, DSBMV, DHADAMARD, DLACPY

!     .. Executable Statements ..

  IF (lwork == -1) THEN
    work(1) = DBLE(max(1, 3*n - 2))
    info = 0
    RETURN
  END IF

  ALLOCATE(ab_save(ldab, n))
  CALL DLACPY('A', ldab, n, ab, ldab, ab_save, ldab)
  DO idir = 1, ndir
    CALL DLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    CALL DSBEV_D(jobz, &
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

END SUBROUTINE DSBEV_DV
