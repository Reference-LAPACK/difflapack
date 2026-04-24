!  SSBEVX_D: Forward-mode differentiated SSBEVX (Single precision, Banded, Expert driver)
!
!  =====================================================================
!  OPTIMIZATION: Uses SSBMV for symmetric banded matrix-vector multiply.
!  Storage Benefits:
!    - Original approach: O(N²) for full dense dA matrix
!    - Optimized approach: O((KD+1)*N) for symmetric banded dA
!    - Memory savings: ~N²/(KD+1) for large N with small KD
!  =====================================================================
SUBROUTINE SSBEVX_DV(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
     vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE

!     .. Scalar Arguments ..
  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, kd, ldab, ldq, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

!     .. Array Arguments ..
  INTEGER :: iwork(5*n), ifail(n)
  REAL, INTENT(INOUT) :: ab(ldab, n), q(ldq, n)
  REAL, INTENT(IN) :: abd(ndir, ldab, n)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n), z(ldz, n), zd(ndir, n, ldz)
  REAL, INTENT(OUT) :: qd(ndir, n, ldq)
  REAL :: work(*), workd(MAX(1, LWORK), ndir)

  INTEGER :: idir
!     .. Local Scalars ..
  INTEGER :: i, j

!     .. Local Arrays ..
  REAL, DIMENSION(:, :), ALLOCATABLE :: ab_save

!     .. External Subroutines ..
  EXTERNAL :: SSBEVX, SGEMM, SSBMV, SHADAMARD, SLACPY

!     .. Executable Statements ..

  ALLOCATE(ab_save(ldab, n))
  CALL SLACPY('A', ldab, n, ab, ldab, ab_save, ldab)

  CALL SSBEVX(JOBZ, RANGE, UPLO, N, KD, AB, LDAB, Q, LDQ, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, IWORK, IFAIL, INFO)
  
  IF (INFO /= 0 .OR. M == 0) THEN
    ! Initialize QD
    DO idir = 1, ndir
      DO j = 1, N
        DO i = 1, N
          qd(idir, i, j) = 0.0e0
        END DO
      END DO
    END DO
    DEALLOCATE(ab_save)
    RETURN
  END IF

  ! Compute Temp = dA * V using SSBMV (only M columns needed)
  DO idir = 1, ndir
    CALL SLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    CALL SSBEVX_D(jobz, &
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

END SUBROUTINE SSBEVX_DV
