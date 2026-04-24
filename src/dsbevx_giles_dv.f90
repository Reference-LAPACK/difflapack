!  DSBEVX_D: Forward-mode differentiated DSBEVX (Symmetric Banded, Expert driver)
!
!  =====================================================================
!  OPTIMIZATION: Uses DSBMV for symmetric banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE DSBEVX_DV(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
     vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, kd, ldab, ldq, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  DOUBLE PRECISION, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(5*n), ifail(n)
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, n), q(ldq, n)
  DOUBLE PRECISION, INTENT(IN) :: abd(ndir, ldab, n)
  DOUBLE PRECISION, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  DOUBLE PRECISION, INTENT(OUT) :: qd(ndir, n, ldq)
  DOUBLE PRECISION :: work(*), workd(MAX(1, LWORK), ndir)

!     .. Parameters ..
  DOUBLE PRECISION, PARAMETER :: ONE = 1.0d0, ZERO = 0.0d0

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  DOUBLE PRECISION, DIMENSION(:, :), ALLOCATABLE :: ab_save

!     .. External Subroutines ..
  EXTERNAL :: DSBEVX, DGEMM, DSBMV, DHADAMARD, DLACPY

!     .. Executable Statements ..

  ALLOCATE(ab_save(ldab, n))
  CALL DLACPY('A', ldab, n, ab, ldab, ab_save, ldab)

  CALL DSBEVX(JOBZ, RANGE, UPLO, N, KD, AB, LDAB, Q, LDQ, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  
  IF (INFO /= 0 .OR. M == 0) THEN
    ! Initialize QD
    DO idir = 1, ndir
      DO j = 1, N
        DO i = 1, N
          qd(idir, i, j) = ZERO
        END DO
      END DO
    END DO
    DEALLOCATE(ab_save)
    RETURN
  END IF

  ! Compute Temp = dA * V using DSBMV (only M columns needed)
  DO idir = 1, ndir
    CALL DLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    CALL DSBEVX_D(jobz, &
&     range, &
&     uplo, &
&     n, &
&     kd, &
&     ab, &
&     abd(idir, 1, 1), &
&     ldab, &
&     q, &
&     qd(idir, 1, 1), &
&     ldq, &
&     vl, &
&     vu, &
&     il, &
&     iu, &
&     abstol, &
&     m, &
&     w, &
&     wd(idir, 1), &
&     z, &
&     zd(idir, 1, 1), &
&     ldz, &
&     work, &
&     workd(idir, 1), &
&     iwork, &
&     ifail, &
&     info)
  END DO
  DEALLOCATE(ab_save)

END SUBROUTINE DSBEVX_DV
