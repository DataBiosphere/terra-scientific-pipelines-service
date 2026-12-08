package bio.terra.pipelines.service;

import static org.awaitility.Awaitility.await;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.times;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.when;

import bio.terra.pipelines.app.configuration.internal.ServiceStateConfiguration;
import bio.terra.pipelines.db.entities.ServiceState;
import bio.terra.pipelines.db.repositories.ServiceStateRepository;
import bio.terra.pipelines.testutils.BaseEmbeddedDbTest;
import java.time.Duration;
import java.time.Instant;
import java.util.Optional;
import java.util.concurrent.atomic.AtomicBoolean;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.springframework.beans.factory.annotation.Autowired;
import org.springframework.dao.DataIntegrityViolationException;

class PauseServiceTest extends BaseEmbeddedDbTest {

  @Autowired PauseService pauseService;
  @Autowired ServiceStateRepository serviceStateRepository;
  @Autowired ServiceStateConfiguration serviceStateConfiguration;

  @BeforeEach
  void clearCache() {
    // the service is a singleton shared across tests while the db is reset after each test
    pauseService.invalidateCache();
  }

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

  @Test
  void isPausedReturnsStaleCachedValueBeforeTtlExpires() {
    // relies on pipelines.service-state.cache-ttl-seconds in application-test.yml being longer
    // than this test takes to run; a TTL of 0 would disable caching and break this test
    assertFalse(pauseService.isPaused());

    // simulates another pod pausing the service
    setPausedInDbDirectlyForTests();

    // db now says paused, but this pod still serves the cached false until the TTL expires
    assertFalse(pauseService.isPaused());
  }

  @Test
  void isPausedReadsDbOncePerTtlAndPicksUpChangeAfterExpiry() {
    // standalone instance with a mocked repository so db reads can be counted without
    // altering the shared Spring context. It uses the TTL from application-test.yml.
    long ttlSeconds = serviceStateConfiguration.cacheTtlSeconds();
    AtomicBoolean pausedInDb = new AtomicBoolean(false);
    ServiceStateRepository mockRepository = mock(ServiceStateRepository.class);
    when(mockRepository.findById(ServiceState.SINGLETON_ID))
        .thenAnswer(
            invocation -> {
              ServiceState state = new ServiceState();
              state.setPaused(pausedInDb.get());
              return Optional.of(state);
            });
    PauseService cachedPauseService = new PauseService(mockRepository, serviceStateConfiguration);

    // repeated calls within the TTL only hit the db once
    assertFalse(cachedPauseService.isPaused());
    assertFalse(cachedPauseService.isPaused());
    assertFalse(cachedPauseService.isPaused());
    verify(mockRepository, times(1)).findById(ServiceState.SINGLETON_ID);

    // simulates another pod pausing the service; this instance still serves the cached value
    pausedInDb.set(true);
    assertFalse(cachedPauseService.isPaused());
    verify(mockRepository, times(1)).findById(ServiceState.SINGLETON_ID);

    // once the TTL expires, the next call reloads from the db and sees the change.
    // atLeast guards against the entry expiring well before the configured TTL.
    await()
        .atLeast(Duration.ofMillis(ttlSeconds * 500)) // roughly half the TTL
        .atMost(Duration.ofSeconds(ttlSeconds * 3))
        .pollInterval(Duration.ofMillis(100))
        .untilAsserted(() -> assertTrue(cachedPauseService.isPaused()));

    // the db was read again after the TTL expired
    verify(mockRepository, times(2)).findById(ServiceState.SINGLETON_ID);
  }

  @Test
  void setPausedInvalidatesCache() {
    assertFalse(pauseService.isPaused());

    pauseService.setPaused(true);

    // setPaused invalidates the cache, so this pod sees the new value immediately
    assertTrue(pauseService.isPaused());

    pauseService.setPaused(false);

    // setPaused invalidates the cache, so this pod sees the new value immediately
    assertFalse(pauseService.isPaused());
  }

  @Test
  void getServiceStateIsNotCached() {
    assertFalse(pauseService.isPaused());

    setPausedInDbDirectlyForTests();

    // getServiceState reads the db directly
    assertTrue(pauseService.getServiceState().isPaused());
    assertFalse(pauseService.isPaused());
  }

  // simulates another pod changing the paused state in the database, bypassing the PauseService
  // cache
  private void setPausedInDbDirectlyForTests() {
    ServiceState state = serviceStateRepository.findById(ServiceState.SINGLETON_ID).get();
    state.setPaused(true);
    serviceStateRepository.save(state);
  }
}
