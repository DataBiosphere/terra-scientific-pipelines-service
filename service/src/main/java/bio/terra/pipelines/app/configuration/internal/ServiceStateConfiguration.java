package bio.terra.pipelines.app.configuration.internal;

import org.springframework.boot.context.properties.ConfigurationProperties;

/**
 * Configuration for the service_state cache.
 *
 * @param cacheTtlSeconds how long the service state (currently only paused) is cached in memory
 *     before being re-read from the database
 */
@ConfigurationProperties(prefix = "pipelines.service-state")
public record ServiceStateConfiguration(long cacheTtlSeconds) {}
