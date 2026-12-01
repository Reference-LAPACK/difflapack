! ZHBEVX_B: reverse-mode adjoint for ZHBEVX (Hermitian banded).
! Supported: JOBZ='V', RANGE='A' only (full spectrum, M=N). Computes ABD (banded adjoint of AB).
! Restores AB from dense ALOCAL after ZHBEVX (LAPACK destroys band storage in place).
SUBROUTINE ZHBEVX_B(jobz, range, uplo, n, kd, ab, abd, ldab, q, ldq, vl, vu, il, iu, abstol, &
                    m, w, wd, z, zd, ldz, work, workd, rwork, iwork, ifail, info)
  IMPLICIT NONE

  CHARACTER, INTENT(IN) :: jobz, range, uplo
  INTEGER, INTENT(IN) :: n, kd, ldab, ldq, ldz, il, iu
  DOUBLE PRECISION, INTENT(IN) :: vl, vu, abstol
  COMPLEX*16, INTENT(INOUT) :: ab(ldab, *), q(ldq, *)
  COMPLEX*16, INTENT(OUT) :: abd(ldab, *)
  INTEGER, INTENT(OUT) :: m, info
  DOUBLE PRECISION, INTENT(OUT) :: w(*)
  COMPLEX*16, INTENT(OUT) :: z(ldz, *)
  DOUBLE PRECISION, INTENT(IN) :: wd(*)
  COMPLEX*16, INTENT(IN) :: zd(ldz, *)
  COMPLEX*16, INTENT(INOUT) :: work(*), workd(*)
  DOUBLE PRECISION :: rwork(*)
  INTEGER, INTENT(INOUT) :: iwork(*), ifail(*)

  LOGICAL :: LSAME
  EXTERNAL :: ZHBEVX, ZHEMM_EIG_REVERSE_CORE, LSAME

  COMPLEX*16, ALLOCATABLE :: alocal(:, :)
  COMPLEX*16, ALLOCATABLE :: abar(:, :)
  INTEGER :: i, j, info_core

  info = 0
  m = 0
  abd(:, 1:n) = (0.0d0, 0.0d0)

  IF (.NOT. LSAME(jobz, 'V')) THEN
    info = -1
    RETURN
  END IF
  IF (.NOT. LSAME(range, 'A')) THEN
    info = -2
    RETURN
  END IF

  ALLOCATE(alocal(n, n))
  alocal = (0.0d0, 0.0d0)

  ! Convert banded AB to dense Hermitian ALOCAL
  IF (LSAME(uplo, 'L')) THEN
    DO j = 1, n
      DO i = j, MIN(n, j + kd)
        alocal(i, j) = ab(1 + i - j, j)
        alocal(j, i) = DCONJG(alocal(i, j))
      END DO
    END DO
  ELSE
    DO j = 1, n
      DO i = MAX(1, j - kd), j
        alocal(i, j) = ab(kd + 1 + i - j, j)
        alocal(j, i) = DCONJG(alocal(i, j))
      END DO
    END DO
  END IF

  CALL ZHBEVX(jobz, range, uplo, n, kd, ab, ldab, q, ldq, vl, vu, il, iu, abstol, m, w, z, ldz, work, rwork, iwork, ifail, info)
  IF (info /= 0) THEN
    ab(1:ldab, 1:n) = (0.0d0, 0.0d0)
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
    ab(1:ldab, 1:n) = (0.0d0, 0.0d0)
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
  abar = (0.0d0, 0.0d0)

  CALL ZHEMM_EIG_REVERSE_CORE(n, uplo, w, wd, z, zd, ldz, abar, n, info_core)
  IF (info_core /= 0) THEN
    info = info_core
    ab(1:ldab, 1:n) = (0.0d0, 0.0d0)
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
  abd(:, 1:n) = (0.0d0, 0.0d0)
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

  ab(1:ldab, 1:n) = (0.0d0, 0.0d0)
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
END SUBROUTINE ZHBEVX_B

