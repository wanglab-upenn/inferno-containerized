# website/Dockerfile — inferno-website (adds the web layer to the pipeline base)
FROM inferno-pipeline:dev

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        apache2 php libapache2-mod-php php-cli && \
    rm -rf /var/lib/apt/lists/*

COPY apache-logging.conf /etc/apache2/conf-enabled/inferno-logging.conf
COPY html/ /var/www/html/
# served, writable output root for pipeline results (handler writes results here; see Task 7 Step 7)
RUN mkdir -p /var/www/html/output/user_data && chown -R www-data:www-data /var/www/html

# data + pipeline output live on mounted volumes at runtime
ENV APACHE_RUN_USER=www-data APACHE_RUN_GROUP=www-data \
    APACHE_LOG_DIR=/var/log/apache2 APACHE_LOCK_DIR=/var/lock/apache2 \
    APACHE_PID_FILE=/var/run/apache2.pid
EXPOSE 80
ENTRYPOINT ["apachectl","-D","FOREGROUND"]
