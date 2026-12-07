package bio.terra.pipelines.service;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import bio.terra.pipelines.db.entities.ServiceState;
import bio.terra.pipelines.db.repositories.ServiceStateRepository;
import bio.terra.pipelines.testutils.BaseEmbeddedDbTest;
import java.time.Instant;
import org.junit.jupiter.api.Test;
import org.springframework.beans.factory.annotation.Autowired;
import org.springframework.dao.DataIntegrityViolationException;

class PauseServiceTest extends BaseEmbeddedDbTest {

  @Autowired PauseService pauseService;
  @Autowired ServiceStateRepository serviceStateRepository;

  @Test
  void seededRowIsUnpaused() {
    assertEquals(1, serviceStateRepository.count());
    assertFalse(pauseService.isPaused());
  }

  @Test
  void missingRowIsTreatedAsUnpaused() {
    serviceStateRepository.deleteAll();

    assertFalse(pauseService.isPaused());

    // pausing recreates the row
    pauseService.pauseService();
    assertTrue(pauseService.isPaused());
    assertEquals(1, serviceStateRepository.count());
  }

  @Test
  void secondRowIsRejectedByCheckConstraint() {
    ServiceState extra = new ServiceState();
    extra.setId(2);
    assertThrows(DataIntegrityViolationException.class, () -> serviceStateRepository.save(extra));
    assertEquals(1, serviceStateRepository.count());
  }

  @Test
  void pauseAndResumeService() {
    Instant before = serviceStateRepository.findById(ServiceState.SINGLETON_ID).get().getUpdated();

    pauseService.pauseService();
    assertTrue(pauseService.isPaused());
    Instant afterPause =
        serviceStateRepository.findById(ServiceState.SINGLETON_ID).get().getUpdated();
    assertTrue(afterPause.isAfter(before));

    pauseService.resumeService();
    assertFalse(pauseService.isPaused());
    assertEquals(1, serviceStateRepository.count());
  }

  @Test
  void setPausedReturnsStateWithFreshUpdatedTimestamp() {
    Instant before = serviceStateRepository.findById(ServiceState.SINGLETON_ID).get().getUpdated();

    ServiceState returned = pauseService.setPaused(true);

    assertTrue(returned.isPaused());
    // checks the object returned by save(), without re-reading from the db
    assertTrue(returned.getUpdated().isAfter(before));
  }

  @Test
  void setPausedToSameValueDoesNotChangeUpdatedTimestamp() {
    // seeded row is unpaused; setting paused=false again is a no-op
    Instant before = serviceStateRepository.findById(ServiceState.SINGLETON_ID).get().getUpdated();

    ServiceState returned = pauseService.setPaused(false);

    assertFalse(returned.isPaused());
    assertEquals(before, returned.getUpdated());
    assertEquals(
        before, serviceStateRepository.findById(ServiceState.SINGLETON_ID).get().getUpdated());
  }

  @Test
  void getServiceStateReturnsSeededRow() {
    ServiceState state = pauseService.getServiceState();

    assertEquals(ServiceState.SINGLETON_ID, state.getId());
    assertFalse(state.isPaused());
    assertNotNull(state.getUpdated());
  }

  @Test
  void getServiceStateMissingRowReturnsUnpausedDefaultWithoutInserting() {
    serviceStateRepository.deleteAll();

    ServiceState state = pauseService.getServiceState();

    assertFalse(state.isPaused());
    assertEquals(0, serviceStateRepository.count());
  }

  @Test
  void setPausedMissingRowInsertsRowAndReturnsState() {
    serviceStateRepository.deleteAll();

    ServiceState returned = pauseService.setPaused(true);

    assertTrue(returned.isPaused());
    assertEquals(1, serviceStateRepository.count());

    ServiceState persisted = serviceStateRepository.findById(ServiceState.SINGLETON_ID).get();
    assertTrue(persisted.isPaused());
    assertNotNull(persisted.getUpdated());
  }

  @Test
  void setPausedFalseAfterTrueReturnsAndPersistsUnpausedState() {
    pauseService.setPaused(true);
    assertTrue(pauseService.isPaused());

    ServiceState returned = pauseService.setPaused(false);

    assertFalse(returned.isPaused());
    assertFalse(pauseService.isPaused());
    assertEquals(1, serviceStateRepository.count());
  }
}
