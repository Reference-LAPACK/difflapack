!  CHBEVX_DV: vector forward mode — restore AB before each CHBEVX_D.
!
!  =====================================================================
SUBROUTINE CHBEVX_DV(jobz, range, uplo, n, kd, ab, abd, ldab, q, qd, ldq, &
     vl, vu, il, iu, abstol, m, w, wd, z, zd, ldz, work, workd, rwork, &
     lwork, iwork, ifail, info, ndir)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: il, iu, kd, ldab, ldq, ldz, lwork, n, ndir
  INTEGER, INTENT(OUT) :: info, m
  REAL, INTENT(IN) :: abstol, vl, vu

  INTEGER :: iwork(5*n), ifail(n)
  COMPLEX, INTENT(INOUT) :: ab(ldab, n), q(ldq, n)
  COMPLEX, INTENT(IN) :: abd(ndir, ldab, n)
  REAL, INTENT(OUT) :: w(n), wd(ndir, n)
  COMPLEX, INTENT(OUT) :: z(ldz, n), zd(ndir, n, ldz)
  REAL, INTENT(OUT) :: qd(ndir, n, ldq)
  COMPLEX :: work(*), workd(MAX(1, LWORK), ndir)
  REAL :: rwork(*)

  REAL, PARAMETER :: DZERO = 0.0E0

  INTEGER :: idir, i, j

  COMPLEX, DIMENSION(:, :), ALLOCATABLE :: ab_save, abd_tmp, zd_tmp
  REAL, DIMENSION(:, :), ALLOCATABLE :: qd_tmp
  REAL :: wd_tmp(n)

  EXTERNAL :: CHBEVX, CHBEVX_D, CLACPY

  ALLOCATE(ab_save(ldab, n))
  ALLOCATE(abd_tmp(ldab, n), zd_tmp(n, ldz), qd_tmp(n, ldq))
  CALL CLACPY('A', ldab, n, ab, ldab, ab_save, ldab)

  CALL CHBEVX(JOBZ, RANGE, UPLO, N, KD, AB, LDAB, Q, LDQ, VL, VU, IL, IU, &
&             ABSTOL, M, W, Z, LDZ, WORK, RWORK, IWORK, IFAIL, INFO)

  IF (INFO /= 0 .OR. M == 0) THEN
    DO idir = 1, ndir
      DO j = 1, N
        DO i = 1, N
          qd(idir, i, j) = DZERO
        END DO
      END DO
    END DO
    DEALLOCATE(ab_save, abd_tmp, zd_tmp, qd_tmp)
    RETURN
  END IF

  DO idir = 1, ndir
    CALL CLACPY('A', ldab, n, ab_save, ldab, ab, ldab)
    DO j = 1, n
      DO i = 1, ldab
        abd_tmp(i, j) = abd(idir, i, j)
      END DO
    END DO
    CALL CHBEVX_D(jobz, range, uplo, n, kd, ab, abd_tmp, ldab, &
         q, qd_tmp, ldq, vl, vu, il, iu, abstol, m, &
         w, wd_tmp, z, zd_tmp, ldz, work, workd(1, idir), &
         rwork, iwork, ifail, info)
    wd(idir, 1:n) = wd_tmp(1:n)
    DO j = 1, ldz
      DO i = 1, n
        zd(idir, i, j) = zd_tmp(i, j)
      END DO
    END DO
    DO j = 1, ldq
      DO i = 1, n
        qd(idir, i, j) = qd_tmp(i, j)
      END DO
    END DO
  END DO
  DEALLOCATE(ab_save, abd_tmp, zd_tmp, qd_tmp)

END SUBROUTINE CHBEVX_DV
