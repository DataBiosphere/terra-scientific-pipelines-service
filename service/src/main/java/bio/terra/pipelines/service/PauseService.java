package bio.terra.pipelines.service;

import bio.terra.pipelines.app.configuration.internal.ServiceStateConfiguration;
import bio.terra.pipelines.db.entities.ServiceState;
import bio.terra.pipelines.db.repositories.ServiceStateRepository;
import com.github.benmanes.caffeine.cache.Cache;
import com.github.benmanes.caffeine.cache.Caffeine;
import com.google.common.annotations.VisibleForTesting;
import java.time.Duration;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;
import org.springframework.stereotype.Service;

/**
 * Single source of truth for whether Teaspoons is paused. State lives in the single-row
 * service_state table so it can be flipped without a deploy. If the row is missing, the service is
 * treated as unpaused.
 */
@Service
public class PauseService {

  private static final Logger logger = LoggerFactory.getLogger(PauseService.class);
  private final ServiceStateRepository serviceStateRepository;

  /**
   * Short-lived in-memory cache of the paused flag to avoid hitting the db on every check. Local
   * writes invalidate it; other pods pick up changes once their entry expires (the configured TTL).
   */
  private final Cache<Integer, Boolean> pausedStateCache;

  public PauseService(
      ServiceStateRepository serviceStateRepository,
      ServiceStateConfiguration serviceStateConfiguration) {
    this.serviceStateRepository = serviceStateRepository;
    this.pausedStateCache =
        Caffeine.newBuilder()
            .expireAfterWrite(Duration.ofSeconds(serviceStateConfiguration.cacheTtlSeconds()))
            .maximumSize(1)
            .build();
  }

  /**
   * Returns whether the service is paused, cached in memory for {@code
   * pipelines.service-state.cache-ttl-seconds}. Local writes invalidate the cache; other pods see
   * changes within the TTL.
   */
  public boolean isPaused() {
    return pausedStateCache.get(ServiceState.SINGLETON_ID, id -> getServiceState().isPaused());
  }

  /** Clears the cached paused state. Tests use this so state doesn't leak between test methods. */
  @VisibleForTesting
  void invalidateCache() {
    pausedStateCache.invalidateAll();
  }

  public void pauseService() {
    setPaused(true);
  }

  public void resumeService() {
    setPaused(false);
  }

  public ServiceState setPaused(boolean paused) {
    ServiceState state = getServiceState();
    boolean previousPaused = state.isPaused();
    state.setPaused(paused);
    ServiceState updatedState = serviceStateRepository.save(state);
    logger.info(
        "Teaspoons service paused state set to {} (was {})",
        updatedState.isPaused(),
        previousPaused);

    // invalidate the cache to refresh the paused state on next read
    pausedStateCache.invalidate(ServiceState.SINGLETON_ID);

    return updatedState;
  }

  /**
   * Returns the service state row from the database, or a default unpaused state if the row is
   * missing. This is read from database on every call as it is only used by Admin APIs.
   */
  public ServiceState getServiceState() {
    // if the row is missing, default to unpaused (saving it will insert the row)
    return serviceStateRepository.findById(ServiceState.SINGLETON_ID).orElseGet(ServiceState::new);
  }
}
