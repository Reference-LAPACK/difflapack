! DSBEVX_B: reverse-mode adjoint for DSBEVX (symmetric banded).
! Supported: JOBZ='V', RANGE='A' only (full spectrum, M=N). Computes ABD (banded adjoint of AB).
! Restores AB from dense ALOCAL after DSBEVX (LAPACK destroys band storage in place).
SUBROUTINE DSBEVX_B(jobz, range, uplo, n, kd, ab, abd, ldab, q, ldq, vl, vu, il, iu, abstol, &
                    m, w, wd, z, zd, ldz, work, workd, iwork, ifail, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, kd, ldab, ldq, ldz, il, iu
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  DOUBLE PRECISION, INTENT(INOUT) :: ab(ldab, *), q(ldq, *)
  DOUBLE PRECISION, INTENT(OUT) :: abd(ldab, *)
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(OUT) :: w(*), z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: wd(*), zd(ldz, *)
  DOUBLE PRECISION, INTENT(INOUT) :: work(*), workd(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)

  LOGICAL :: LSAME
  EXTERNAL :: DSBEVX, DSYMM_EIG_GILES_REVERSE_CORE, LSAME

  DOUBLE PRECISION, ALLOCATABLE :: alocal(:, :)
  DOUBLE PRECISION, ALLOCATABLE :: abar(:, :)
  INTEGER :: i, j, info_core

  info = 0
  m = 0
  abd(:, 1:n) = 0.0d0

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(alocal(n, n))
  alocal = 0.0d0

  ! Convert banded AB to dense symmetric ALOCAL
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, MIN(n, j + kd)
        alocal(i, j) = ab(1 + i - j, j)
        alocal(j, i) = alocal(i, j)
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = MAX(1, j - kd), j
        alocal(i, j) = ab(kd + 1 + i - j, j)
        alocal(j, i) = alocal(i, j)
      END DO
    END DO
  END IF

  CALL DSBEVX(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, iwork, ifail, info)
  IF (info /= 0) THEN
    ab(1:ldab, 1:n) = 0.0d0
    IF (LSAME(uplo, 'L')) THEN
      DO j = 1, n
        DO i = j, MIN(n, j + kd)
          ab(1 + i - j, j) = alocal(i, j)
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = MAX(1, j - kd), j
          ab(kd + 1 + i - j, j) = alocal(i, j)
        END DO
      END DO
    END IF
    DEALLOCATE(alocal)
    RETURN
  END IF
  IF (m /= n) THEN
    info = -3
    ab(1:ldab, 1:n) = 0.0d0
    IF (LSAME(uplo, 'L')) THEN
      DO j = 1, n
        DO i = j, MIN(n, j + kd)
          ab(1 + i - j, j) = alocal(i, j)
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = MAX(1, j - kd), j
          ab(kd + 1 + i - j, j) = alocal(i, j)
        END DO
      END DO
    END IF
    DEALLOCATE(alocal)
    RETURN
  END IF

  ALLOCATE(abar(n, n))
  abar = 0.0d0

  CALL DSYMM_EIG_GILES_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    ab(1:ldab, 1:n) = 0.0d0
    IF (LSAME(uplo, 'L')) THEN
      DO j = 1, n
        DO i = j, MIN(n, j + kd)
          ab(1 + i - j, j) = alocal(i, j)
        END DO
      END DO
    ELSE
      DO j = 1, n
        DO i = MAX(1, j - kd), j
          ab(kd + 1 + i - j, j) = alocal(i, j)
        END DO
      END DO
    END IF
    DEALLOCATE(alocal, abar)
    RETURN
  END IF

  ! Pack dense adjoint into banded ABD (store only specified triangle)
  abd(:, 1:n) = 0.0d0
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, MIN(n, j + kd)
        abd(1 + i - j, j) = abar(i, j)
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = MAX(1, j - kd), j
        abd(kd + 1 + i - j, j) = abar(i, j)
      END DO
    END DO
  END IF

  ab(1:ldab, 1:n) = 0.0d0
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, MIN(n, j + kd)
        ab(1 + i - j, j) = alocal(i, j)
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = MAX(1, j - kd), j
        ab(kd + 1 + i - j, j) = alocal(i, j)
      END DO
    END DO
  END IF
  DEALLOCATE(alocal, abar)
END SUBROUTINE DSBEVX_B

